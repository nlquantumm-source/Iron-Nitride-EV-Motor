"""Draws and meshes the shapes to solve, with Gmsh. Lengths are metres outside this file and millimetres inside it.

A motor mesh is one pole in two loose halves, rotor and stator. They meet on a circle in the middle of the airgap where both
have the same evenly spaced nodes, so the solver can tie them together at any whole number of steps.
"""
import math
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path

import gmsh
import numpy as np
from scipy.spatial import cKDTree

from data import pocket
from sim.system import magnet_corners, pocket_sizes, resized

MM = 1e3
HALF_POLE = math.pi / 8
REFERENCE_RADIUS = 0.1175  # stator outer radius of all four motors, m
GAP_STEPS = 270  # mesh steps across one pole along the airgap circle: one sixth of a degree each
OUTSIDE, SHAFT, ROTOR_GAP, STATOR_GAP = 1, 2, 5, 6
# The sides of the pole, low angle and high angle. Rotor and stator have their own, because both own a node where they meet.
ROTOR_SIDES, STATOR_SIDES = (3, 4), (7, 8)


@dataclass
class Mesh:
    path: str
    regions: dict = field(default_factory=dict)  # name -> region number in the mesh file
    checks: dict = field(default_factory=dict)


@contextmanager
def session(scale=1.0):
    """The mesher draws in millimetres and writes metres, times the scale."""
    gmsh.initialize(interruptible=False)
    try:
        for name, value in {"General.Verbosity": 1, "General.NumThreads": 1, "Mesh.MshFileVersion": 2.2, "Mesh.ScalingFactor": scale / MM,
                            "Mesh.MeshSizeExtendFromBoundary": 0, "Mesh.MeshSizeFromPoints": 0, "Mesh.MeshSizeFromCurvature": 12,
                            "Mesh.Algorithm": 6, "Mesh.HighOrderOptimize": 0}.items():
            gmsh.option.setNumber(name, value)
        yield gmsh.model.occ
    finally:
        gmsh.finalize()


def polygon(points):
    occ = gmsh.model.occ
    corners = [occ.addPoint(x, y, 0) for x, y in np.asarray(points) * MM]
    lines = [occ.addLine(a, b) for a, b in zip(corners, corners[1:] + corners[:1])]
    return occ.addPlaneSurface([occ.addCurveLoop(lines)])


def rounded_pocket(sizes, mirror):
    occ = gmsh.model.occ
    ends = []
    curves = []
    for start, centre, end, _ in pocket.arcs(sizes):
        a, c, b = (occ.addPoint(p[0] * MM, mirror * p[1] * MM, 0) for p in (start, centre, end))
        ends.append((a, b))
        curves.append(occ.addCircleArc(a, c, b))
    loop = []
    for k in range(4):
        loop += [curves[k], occ.addLine(ends[k][1], ends[(k + 1) % 4][0])]
    return occ.addPlaneSurface([occ.addCurveLoop(loop)])


def sector(inner, outer):
    """Part of a ring between the two sides of the pole."""
    occ = gmsh.model.occ

    def at(radius, angle):
        return occ.addPoint(radius * MM * math.cos(angle), radius * MM * math.sin(angle), 0)

    centre = occ.addPoint(0, 0, 0)
    low, high = at(outer, -HALF_POLE), at(outer, HALF_POLE)
    rim = occ.addCircleArc(low, centre, high)
    if inner == 0:
        return occ.addPlaneSurface([occ.addCurveLoop([occ.addLine(centre, low), rim, occ.addLine(high, centre)])])
    first, last = at(inner, -HALF_POLE), at(inner, HALF_POLE)
    return occ.addPlaneSurface([occ.addCurveLoop(
        [occ.addLine(first, low), rim, occ.addLine(high, last), occ.addCircleArc(last, centre, first)])])


def assemble(parts):
    """Cuts overlapping parts apart. A later part wins over an earlier one. Returns name -> surfaces."""
    occ = gmsh.model.occ
    tools = [(2, tag) for _, tag in parts]
    _, pieces = occ.fragment(tools[:1], tools[1:]) if len(tools) > 1 else (None, [tools])
    occ.synchronize()
    owner = {}
    for (name, _), found in zip(parts, pieces):
        for _, tag in found:
            owner[tag] = name
    regions = {name: [] for name, _ in parts}
    for tag, name in owner.items():
        regions[name].append(tag)
    return regions


def turned(points, angle):
    c, s = math.cos(angle), math.sin(angle)
    return np.asarray(points) @ np.array([[c, s], [-s, c]])


def rotor_parts(motor, air_shaft):
    g = motor["geometry"]
    parts = [("rotor_gap", sector(g["rotor_radius"], sliding_radius(g))), ("rotor_iron", sector(g["shaft_radius"], g["rotor_radius"]))]
    if air_shaft:
        parts.append(("shaft_air", sector(0, g["shaft_radius"])))
    for name, layer in motor["magnets"].items():
        for side, mirror in (("low", 1), ("high", -1)):
            parts.append((f"pocket_{name}_{side}", rounded_pocket(pocket_sizes(layer), mirror)))
            parts.append((f"magnet_{name}_{side}", polygon(magnet_corners(layer) * [1, mirror])))
    return parts


def stator_parts(motor, air_ring):
    g = motor["geometry"]
    bore, outer, start, end = g["bore_radius"], g["stator_outer_radius"], g["slot_from_radius"], g["slot_to_radius"]
    parts = [("stator_iron", sector(bore, outer))]
    if air_ring:
        parts.append(("outer_air", sector(outer, 2 * outer)))
    pins = int(g["conductors_per_slot"])
    pitch, half_slot, half_opening = (end - start) / pins, g["slot_width"] / 2, g["slot_opening"] / 2
    shrink = math.sqrt(g["conductor_area"] / (g["slot_width"] * pitch))
    inside = bore - 0.2 * (bore - sliding_radius(g))
    slot = [[inside, -half_opening], [start, -half_opening], [start, -half_slot], [end, -half_slot],
            [end, half_slot], [start, half_slot], [start, half_opening], [inside, half_opening]]
    for k in range(6):
        angle = slot_angle(k)
        parts.append((f"slot_{k}", polygon(turned(slot, angle))))
        for pin in range(pins):
            middle, half, side = start + (pin + 0.5) * pitch, shrink * pitch / 2, shrink * half_slot
            corners = [[middle - half, -side], [middle + half, -side], [middle + half, side], [middle - half, side]]
            parts.append((f"pin_{k}_{pin}", polygon(turned(corners, angle))))
    parts.append(("stator_gap", sector(sliding_radius(g), bore)))
    return parts


def slot_angle(k):
    return math.radians(7.5 * k - 18.75)


def sliding_radius(g):
    return (g["rotor_radius"] + g["bore_radius"]) / 2


def curves_where(test):
    """Curves whose ends and middle all pass the test, which takes radius and angle."""
    found = []
    for _, tag in gmsh.model.getEntities(1):
        low, high = gmsh.model.getParametrizationBounds(1, tag)
        points = np.array([gmsh.model.getValue(1, tag, [low[0] + s * (high[0] - low[0])]) for s in (0, 0.5, 1)])
        radius, angle = np.hypot(points[:, 0], points[:, 1]), np.arctan2(points[:, 1], points[:, 0])
        if test(radius, angle):
            found.append(tag)
    return found


def on_circle(radius):
    return lambda r, _: np.allclose(r, radius * MM, atol=1e-6)


def on_side(sign):
    return lambda r, a: np.ptp(r) > 1e-6 and np.allclose(a[r > 1e-6], sign * HALF_POLE, atol=1e-9)


def grow(curves, small, large, reach):
    """Element size: small at the curves, large beyond the reach."""
    fields = gmsh.model.mesh.field
    near = fields.add("Distance")
    fields.setNumbers(near, "CurvesList", curves)
    fields.setNumber(near, "Sampling", 60)
    size = fields.add("Threshold")
    for name, value in (("InField", near), ("SizeMin", small), ("SizeMax", large), ("DistMin", small), ("DistMax", reach)):
        fields.setNumber(size, name, value)
    return size


def set_sizes(sizes):
    fields = gmsh.model.mesh.field
    smallest = fields.add("Min")
    fields.setNumbers(smallest, "FieldsList", sizes)
    fields.setAsBackgroundMesh(smallest)


def name_groups(regions, boundaries):
    numbers = {}
    for name, surfaces in regions.items():
        if surfaces:
            numbers[name] = len(numbers) + 1
            gmsh.model.addPhysicalGroup(2, surfaces, numbers[name])
    for number, curves in boundaries.items():
        if curves:
            gmsh.model.addPhysicalGroup(1, curves, number)
    return numbers


def generate(path):
    gmsh.logger.start()
    gmsh.model.mesh.generate(2)
    warnings = [line for line in gmsh.logger.get() if line.startswith(("Warning", "Error"))]
    gmsh.logger.stop()
    if warnings:
        raise RuntimeError(f"the mesher warns: {warnings[0]}")
    gmsh.model.mesh.setOrder(2)
    if len(clockwise := clockwise_triangles()):
        gmsh.model.mesh.reverseElements(clockwise)
    gmsh.write(str(path))
    drop_periodic_section(path)


def clockwise_triangles():
    """Triangles whose corners run clockwise. The solver needs them counterclockwise, so that every area is positive."""
    tags, coordinates, _ = gmsh.model.mesh.getNodes()
    where = np.zeros((int(tags.max()) + 1, 2))
    where[tags] = coordinates.reshape(-1, 3)[:, :2]
    kinds, elements, nodes = gmsh.model.mesh.getElements(2)
    if len(kinds) != 1:
        raise RuntimeError("the mesh should hold one kind of triangle")
    a, b, c = where[nodes[0].reshape(len(elements[0]), -1)[:, :3]].transpose(1, 0, 2)
    turn = (b - a)[:, 0] * (c - a)[:, 1] - (b - a)[:, 1] * (c - a)[:, 0]
    return elements[0][turn <= 0]


def drop_periodic_section(path):
    """MFEM would glue the listed sides together with equal fields. The poles need opposite fields, which the solver ties itself."""
    text = Path(path).read_text()
    start, end = text.find("$Periodic"), text.find("$EndPeriodic")
    if start >= 0:
        Path(path).write_text(text[:start] + text[end + len("$EndPeriodic\n"):])


def pole_mesh(path, build, slide, inner, outer, sizes, steps, scale=1.0):
    """One pole: a rotor and a stator half, meshed apart, that meet on evenly spaced nodes along the sliding circle."""
    with session(scale):
        rotor, stator = (assemble(parts) for parts in build())
        regions = {**rotor, **stator}
        turning = {tag for tags in rotor.values() for tag in tags}
        gap = curves_where(on_circle(slide))

        def split(curves):
            turns = [bool(set(gmsh.model.getAdjacencies(1, tag)[0]) & turning) for tag in curves]
            return [[tag for tag, on_rotor in zip(curves, turns) if on_rotor == wanted] for wanted in (True, False)]

        sides = {sign: curves_where(on_side(sign)) for sign in (-1, 1)}
        (rotor_low, stator_low), (rotor_high, stator_high), (rotor_gap, stator_gap) = split(sides[-1]), split(sides[1]), split(gap)
        boundaries = {OUTSIDE: curves_where(on_circle(outer)), SHAFT: curves_where(on_circle(inner)) if inner else [], ROTOR_GAP: rotor_gap,
                      STATOR_GAP: stator_gap, **dict(zip(ROTOR_SIDES, (rotor_low, rotor_high))), **dict(zip(STATOR_SIDES, (stator_low, stator_high)))}
        numbers = name_groups(regions, boundaries)
        for tag in gap:
            gmsh.model.mesh.setTransfiniteCurve(tag, steps + 1)
        match_sides(sides)
        set_sizes(sizes(regions, gap))
        generate(path)
        return Mesh(str(path), numbers, motor_checks(regions, boundaries))


def motor_mesh(motor, path, fineness=1.0, air_shaft=False, air_ring=False):
    """One pole of a motor. A fineness of 2 halves every element size.

    Every motor is drawn at the size that gives its stator the reference radius, so a scaled motor has exactly the same mesh, scaled."""
    scale = motor["geometry"]["stator_outer_radius"] / REFERENCE_RADIUS
    motor = resized(motor, 1 / scale)
    g = motor["geometry"]
    slide = sliding_radius(g)
    unit = 1 / fineness
    step = 2 * HALF_POLE * slide * MM / GAP_STEPS / fineness

    def sizes(regions, gap):
        rims = curves_where(on_circle(g["rotor_radius"])) + curves_where(on_circle(g["bore_radius"])) + gap
        shapes = [c for name, tags in regions.items() if name.startswith(("pocket", "slot", "magnet", "pin")) for t in tags
                  for c in gmsh.model.getAdjacencies(2, t)[1]]
        return [grow(rims, 1.1 * step, 3 * unit, 14 * unit * fineness), grow(shapes, 0.55 * unit, 3 * unit, 14 * unit * fineness)]

    return pole_mesh(path, lambda: (rotor_parts(motor, air_shaft), stator_parts(motor, air_ring)), slide,
                     None if air_shaft else g["shaft_radius"], (2 if air_ring else 1) * g["stator_outer_radius"], sizes, round(GAP_STEPS * fineness), scale)


def smooth_mesh(rotor_radius, bore_radius, path, shaft_radius=None, stator_outer_radius=None, fineness=1):
    """One pole with no slots or pockets. Without the two outer radii, only the airgap."""
    slide = (rotor_radius + bore_radius) / 2
    step = 2 * HALF_POLE * slide * MM / GAP_STEPS / fineness

    def build():
        rotor, stator = [("rotor_gap", sector(rotor_radius, slide))], [("stator_gap", sector(slide, bore_radius))]
        if shaft_radius:
            rotor.append(("rotor", sector(shaft_radius, rotor_radius)))
        if stator_outer_radius:
            stator.append(("stator", sector(bore_radius, stator_outer_radius)))
        return rotor, stator

    def sizes(_, gap):
        return [grow(curves_where(on_circle(rotor_radius)) + curves_where(on_circle(bore_radius)) + gap, 1.1 * step, 3 / fineness, 14)]

    return pole_mesh(path, build, slide, shaft_radius or rotor_radius, stator_outer_radius or bore_radius, sizes, GAP_STEPS * fineness)


def two_poles(one, path):
    """The mesh of one pole and its copy, turned to the next pole. The copy's names end in _next, its boundary numbers are 10 higher."""
    words = [line.split() for line in Path(one.path).read_text().splitlines()]
    start = {line[0]: k for k, line in enumerate(words) if line and line[0].startswith("$")}
    nodes = words[start["$Nodes"] + 2:start["$EndNodes"]]
    elements = words[start["$Elements"] + 2:start["$EndElements"]]
    highest, regions = max(int(node[0]) for node in nodes), len(one.regions)
    c, s = math.cos(2 * HALF_POLE), math.sin(2 * HALF_POLE)
    copied_nodes = [[str(int(n) + highest), repr(c * float(x) - s * float(y)), repr(s * float(x) + c * float(y)), z] for n, x, y, z in nodes]
    copied_elements = []
    for number, kind, tags, group, shape, *corners in elements:
        shift = 10 if kind == "8" else regions
        copied_elements.append([str(int(number) + len(elements)), kind, tags, str(int(group) + shift), str(int(shape) + 100000),
                                *(str(int(corner) + highest) for corner in corners)])
    lines = ["$MeshFormat", "2.2 0 8", "$EndMeshFormat", "$Nodes", str(2 * len(nodes)), *map(" ".join, nodes + copied_nodes), "$EndNodes",
             "$Elements", str(2 * len(elements)), *map(" ".join, elements + copied_elements), "$EndElements"]
    Path(path).write_text("\n".join(lines) + "\n")
    return Mesh(str(path), {**one.regions, **{f"{name}_next": number + regions for name, number in one.regions.items()}})


def match_sides(sides):
    """Nodes on one side of the pole are the turned copies of those on the other."""
    turn = 2 * HALF_POLE
    matrix = [math.cos(turn), -math.sin(turn), 0, 0, math.sin(turn), math.cos(turn), 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]

    def key(tag):
        return sorted(round(math.hypot(*gmsh.model.getValue(0, p, [])[:2]), 5) for p in gmsh.model.getAdjacencies(1, tag)[1])

    low, high = (sorted(sides[sign], key=key) for sign in (-1, 1))
    if [key(t) for t in low] != [key(t) for t in high]:
        raise ValueError("the two sides of the pole are cut differently")
    gmsh.model.mesh.setPeriodic(1, high, low, matrix)


def nodes_on(curves):
    found = {}
    for tag in curves:
        numbers, points, _ = gmsh.model.mesh.getNodes(1, tag, includeBoundary=True)
        found.update(zip(numbers.tolist(), np.reshape(points, (-1, 3))[:, :2].tolist()))
    return np.array(list(found.values()))


def unmatched(first, second, angle):
    """Nodes of either set with no partner in the other after a turn. Partners are within a nanometre."""
    first = turned(first, angle)
    return int(sum((cKDTree(a).query(b)[0] > 1e-6).sum() for a, b in ((first, second), (second, first))))


def motor_checks(regions, boundaries):
    triangles = [t for tags in gmsh.model.mesh.getElements(2)[1] for t in tags]
    named = {tag for _, group in gmsh.model.getPhysicalGroups(2) for tag in gmsh.model.getEntitiesForPhysicalGroup(2, group)}
    rotor, stator = nodes_on(boundaries[ROTOR_GAP]), nodes_on(boundaries[STATOR_GAP])
    angles = np.sort(np.arctan2(rotor[:, 1], rotor[:, 0]))
    spacing = np.diff(angles)
    return {"inverted_elements": len(clockwise_triangles()) + int((gmsh.model.mesh.getElementQualities(triangles, "minDetJac") <= 0).sum()),
            "unnamed_regions": len({tag for _, tag in gmsh.model.getEntities(2)} - named),
            "unmatched_side_nodes": sum(unmatched(nodes_on(boundaries[low]), nodes_on(boundaries[high]), 2 * HALF_POLE)
                                        for low, high in (ROTOR_SIDES, STATOR_SIDES)),
            "unmatched_gap_nodes": unmatched(rotor, stator, 0.0),
            "slots_in_pole": sum(name.startswith("slot") for name, tags in regions.items() if tags),
            "conductors_in_pole": sum(name.startswith("pin") for name, tags in regions.items() if tags),
            "largest_spacing_error": float(abs(spacing / spacing.mean() - 1).max()),
            "elements": len(triangles)}


def rings_mesh(radii, path, sizes):
    """Discs inside each other, named ring_0 outwards, each with its own element size in metres."""
    with session() as occ:
        parts = [(f"ring_{k}", occ.addDisk(0, 0, 0, r * MM, r * MM)) for k, r in reversed(list(enumerate(radii)))]
        regions = assemble(parts)
        numbers = name_groups(regions, {OUTSIDE: curves_where(on_circle(radii[-1]))})
        fields = gmsh.model.mesh.field
        limits = []
        for k, size in enumerate(sizes):
            constant = fields.add("Constant")
            fields.setNumbers(constant, "SurfacesList", regions[f"ring_{k}"])
            fields.setNumber(constant, "IncludeBoundary", 1)
            fields.setNumber(constant, "VIn", size * MM)
            fields.setNumber(constant, "VOut", max(sizes) * MM)
            limits.append(constant)
        set_sizes(limits)
        generate(path)
        return Mesh(str(path), numbers)


def block_mesh(angle, half_width, outer, path, size):
    """A square block turned by an angle, inside a disc of air."""
    square = half_width * np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]])
    with session() as occ:
        regions = assemble([("air", occ.addDisk(0, 0, 0, outer * MM, outer * MM)), ("magnet", polygon(turned(square, angle)))])
        numbers = name_groups(regions, {OUTSIDE: curves_where(on_circle(outer))})
        edges = [c for t in regions["magnet"] for c in gmsh.model.getAdjacencies(2, t)[1]]
        set_sizes([grow(edges, size * MM, 5 * size * MM, outer * MM)])
        generate(path)
        return Mesh(str(path), numbers)
