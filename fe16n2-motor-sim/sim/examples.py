"""Simple shapes with exact answers, solved with the same field solver as the motors."""
import math

import numpy as np

from sim import field, mesh

AIR = field.linear(1.0)


def disc_area(outer, inner=0.0):
    return math.pi * (outer**2 - inner**2)


def round_wire(problem, folder):
    current, wire, outer = problem["current_A"], problem["wire_radius_m"], problem["outer_radius_m"]
    shape = mesh.rings_mesh([wire, outer], folder / "wire.msh", [wire / 12, outer / 30])
    case = field.Case(shape)
    case.region("ring_0", AIR, current / disc_area(wire))
    case.region("ring_1", AIR)
    case.fix(mesh.OUTSIDE)
    case.points([(0, 0), (0.0025, 0), (0.02, 0)] + [(r * outer * 0.99, 0) for r in np.linspace(0, 1, 41)])
    if problem.get("report") == "inductance":
        case.winding(0, "ring_0", 1 / disc_area(wire))
        return {"L_H_per_m": case.solve()[0].linkages[0] / current}
    step, = case.solve()
    points = np.array(step.points)
    return {"A_centre_Wb_per_m": points[0, 0], "B_inside_T": points[1, 2], "B_outside_T": points[2, 2],
            "energy_J_per_m": sum(work[0] for work in step.work.values()) / 2, "B_max_T": float(np.hypot(points[:, 1], points[:, 2]).max())}


def ring_case(material, current, folder, inner=0.02, outer=0.03, around=False):
    wire, edge = 0.005, 0.05
    shape = mesh.rings_mesh([wire, inner, outer, edge], folder / "ring.msh", [0.001, 0.002, (outer - inner) / 16, 0.002])
    case = field.Case(shape)
    case.region("ring_0", AIR, current / disc_area(wire))
    case.region("ring_1", AIR)
    case.region("ring_2", material, around=around)
    case.region("ring_3", AIR)
    case.fix(mesh.OUTSIDE)
    return case


def ring_around_wire(problem, folder):
    case = ring_case(field.test_material(problem["material"]), problem["current_A"], folder, around=problem.get("magnetized") == "around")
    radii = [0.021, 0.025, 0.029, 0.04]
    if problem.get("report") == "inductance":
        case.winding(0, "ring_0", 1 / disc_area(0.005))
        case.respond()
        case.points([(0.02, 0), (0.03, 0)])
        step, = case.solve()
        (inside, *_), (outside, *_) = step.points
        (inner_change, *_), (outer_change, *_) = step.responses
        return {"apparent_H_per_m": (inside - outside) / problem["current_A"], "incremental_H_per_m": inner_change - outer_change}
    angles = np.radians(np.arange(7, 367, 30))
    case.points([(r * math.cos(a), r * math.sin(a)) for r in radii for a in angles] + [(0.02, 0), (0.03, 0)])
    step, = case.solve()
    points = np.array(step.points)
    b = points[:-2, 2] * np.cos(np.tile(angles, 4)) - points[:-2, 1] * np.sin(np.tile(angles, 4))
    at_inner, at_middle, at_outer, beyond = b.reshape(4, -1).mean(axis=1).tolist()
    answers = {"B_inner_T": at_inner, "B_ring_T": at_middle, "B_outer_T": at_outer, "B_beyond_ring_T": beyond,
               "flux_Wb_per_m": points[-2, 0] - points[-1, 0]}
    if problem.get("report") == "newton_order":
        answers["newton_order"] = field.newton_order(step.residuals)
    return answers


def cylinder_in_field(problem, folder):
    radius, outer = problem["cylinder_radius_m"], problem["outer_radius_m"]
    case = field.Case(mesh.rings_mesh([radius, outer], folder / "cylinder.msh", [radius / 10, outer / 30]))
    case.region("ring_0", field.test_material(problem["material"]))
    case.region("ring_1", AIR)
    case.fix(mesh.OUTSIDE, flux_density=(problem["applied_B_T"], 0.0))
    case.points([(0, 0)])
    step, = case.solve()
    return {"B_inside_T": step.points[0][1]}


def magnet_cylinder(problem, folder):
    radius, outer = problem["cylinder_radius_m"], problem["outer_radius_m"]
    case = field.Case(mesh.rings_mesh([radius, outer], folder / "cylinder.msh", [radius / 10, outer / 30]))
    case.region("ring_0", field.test_material(problem["material"]))
    case.region("ring_1", AIR)
    case.fix(mesh.OUTSIDE)
    case.points([(0, 0)])
    step, = case.solve()
    return {"B_inside_T": step.points[0][1], "H_inside_A_per_m": step.points[0][3]}


def steel_tangent(problem, _):
    automatic, by_hand = field.steel_tangents(field.test_material(problem["material"]), problem["B_T"])
    if not np.allclose(automatic, by_hand, rtol=1e-9, atol=1e-9 * max(map(abs, by_hand))):
        raise RuntimeError("automatic and hand-made derivatives differ")
    return {"dHx_dBx": automatic[0], "dHx_dBy": automatic[1], "dHy_dBy": automatic[3]}


def ring_magnet_history(problem, folder):
    inner, outer = problem["radii_m"]
    material = problem["material"]
    case = ring_case(field.test_material(material), -1.0, folder, inner, outer, around=True)
    last = np.array(case.solve(*problem["opposing_currents_A"])[-1].magnets)
    radius, area, b, left = np.hypot(last[:, 1], last[:, 2]), last[:, 3], last[:, 5], last[:, 6]
    if problem.get("report") == "damaged_share":
        return {"damaged_share": float(area[left < material["remanence_T"] * (1 - 1e-9)].sum() / area.sum())}
    near = abs(radius - problem["probe_radius_m"]) < 3e-4
    return {name: float(np.polyval(np.polyfit(radius[near] - problem["probe_radius_m"], values[near], 1), 0))
            for name, values in (("remanence_left_T", left), ("B_final_T", b))}


def magnet_block_rotated(problem, folder):
    """The same block in the same slanted field, turned as a whole."""
    left = []
    for degrees in problem["angles_deg"]:
        angle = math.radians(degrees)
        easy = (math.cos(angle), math.sin(angle))
        case = field.Case(mesh.block_mesh(angle, 0.01, 0.05, folder / f"block_{degrees}.msh", 0.0005))
        case.region("magnet", field.test_material(problem["material"]), easy=easy)
        case.region("air", AIR)
        slanted = (math.cos(angle + math.radians(20)), math.sin(angle + math.radians(20)))
        case.fix(mesh.OUTSIDE, flux_density=(0.3 * slanted[0], 0.3 * slanted[1]))
        step, = case.solve()
        points = np.array(step.magnets)
        left.append(float(points[:, 3] @ points[:, 6] / points[:, 3].sum()))
    if not 0.5 < left[0] < 0.99:
        raise RuntimeError("this field does not test demagnetization")
    lost = [problem["material"]["remanence_T"] - value for value in left]
    return {"difference_share": (max(lost) - min(lost)) / max(lost)}
