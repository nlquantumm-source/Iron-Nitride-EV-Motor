"""Facts that follow from the system file alone, before any field is solved. Used to find contradictions."""
import copy
import math

import numpy as np
from scipy.spatial import cKDTree

from data import pocket
from sim.inputs import AREA, LENGTH, MU0, POSITIVE, SIGNED


def pocket_sizes(layer):
    """Sizes in metres and degrees, as data/pocket.py wants them."""
    return {name: math.degrees(value) if name.endswith("angle") else value for name, value in layer.items()}


def magnet_corners(layer):
    sizes = pocket_sizes(layer)
    arm = -layer["half_angle"]
    along = np.array([math.cos(arm), math.sin(arm)])
    inward = np.array([math.sin(arm), -math.cos(arm)])
    first = pocket.corners(sizes)[0] + layer["magnet_start"] * along
    far, deep = layer["magnet_length"] * along, layer["thickness"] * inward
    return np.array([first, first + far, first + far + deep, first + deep])


def inside(points, outline, slack):
    """True for points inside the outline, or within the slack of it."""
    x, y = outline.T
    x2, y2 = np.roll(x, -1), np.roll(y, -1)
    result = []
    for px, py in points:
        crosses = (y > py) != (y2 > py)
        hits = px < (x2 - x)[crosses] * (py - y[crosses]) / (y2 - y)[crosses] + x[crosses]
        result.append(np.count_nonzero(hits) % 2 == 1)
    return np.array(result) | (cKDTree(outline).query(points)[0] <= slack)


def layer_gap(inner, outer):
    """Iron between the layers: from the inner layer's airgap side to the outer layer's shaft side, at the outer layer's rib corner."""
    first, low = pocket.corners(pocket_sizes(inner))[0], pocket.corners(pocket_sizes(outer))[1]
    arm = -inner["half_angle"]
    return float((low - first) @ np.array([-math.sin(arm), math.cos(arm)]))


def slot_area(g):
    """Slot body plus its opening, for one slot."""
    return g["slot_width"] * (g["slot_to_radius"] - g["slot_from_radius"]) + g["slot_opening"] * (g["slot_from_radius"] - g["bore_radius"])


def facts(system, motor_name):
    motor = system["motors"][motor_name]
    g, layers, operation = motor["geometry"], motor["magnets"], motor["operation"]
    poles = 2 * g["pole_pairs"]
    outlines = {name: pocket.outline(pocket_sizes(layer), 5e-5) for name, layer in layers.items()}
    magnet_area = 2 * sum(layer["thickness"] * layer["magnet_length"] for layer in layers.values())
    pocket_area = 2 * sum(pocket.area(line) for line in outlines.values())
    rings = math.pi * (g["stator_outer_radius"]**2 - g["bore_radius"]**2 + g["rotor_radius"]**2 - g["shaft_radius"]**2)
    iron_area = rings - g["slots"] * slot_area(g) - poles * pocket_area
    turns = g["slots"] * g["conductors_per_slot"] / (6 * g["parallel_paths"])
    density = operation["peak_current"] / math.sqrt(2) / g["parallel_paths"] / g["conductor_area"]
    edge = np.array([math.sin(math.pi / poles), math.cos(math.pi / poles)])
    bridges = {name: g["rotor_radius"] - float(np.hypot(*line.T).max()) for name, line in outlines.items()}
    faults = [
        min(pocket.shortest_edge(pocket_sizes(layer)) for layer in layers.values()) < 0,
        min(bridges.values()) <= 0,
        min(float((line @ edge).min()) for line in outlines.values()) <= 0,
        max(float(line[:, 1].max()) for line in outlines.values()) >= 0,
        float(cKDTree(outlines["inner"]).query(outlines["outer"])[0].min()) < 1e-3,
        inside(outlines["outer"][:1], outlines["inner"], 0).any(),
        not all(inside(magnet_corners(layer), outlines[name], 5e-4).all() for name, layer in layers.items()),
        not g["shaft_radius"] < g["rotor_radius"] < g["bore_radius"] < g["slot_from_radius"] < g["slot_to_radius"] < g["stator_outer_radius"],
        g["conductors_per_slot"] * g["conductor_area"] >= g["slot_width"] * (g["slot_to_radius"] - g["slot_from_radius"]),
    ]
    return {"magnet_area_mm2": magnet_area * 1e6,
            "airgap_mm": (g["bore_radius"] - g["rotor_radius"]) * 1e3,
            "iron_between_layers_mm": layer_gap(layers["inner"], layers["outer"]) * 1e3,
            "series_turns_from_winding": turns,
            "series_turns_error": abs(turns - g["series_turns"]),
            "current_density_A_per_mm2": density * 1e-6,
            "iron_area_mm2": iron_area / poles * 1e6,
            "iron_mass_kg": iron_area * g["stack_length"] * system["materials"]["NO27"]["density"],
            "parts_out_of_place": int(sum(map(bool, faults))),
            "fits": int(not any(faults)),
            "bridge_inner_mm": bridges["inner"] * 1e3, "bridge_outer_mm": bridges["outer"] * 1e3}


def changed(system, motor_name, changes):
    """A copy with some of a motor's sizes replaced (SI units), to test that a misfit is noticed."""
    system = copy.deepcopy(system)
    for path, value in changes.items():
        *groups, name = path.split("/")
        target = system["motors"][motor_name]
        for group in groups:
            target = target[group]
        if name not in target:
            raise KeyError(path)
        target[name] = value
    return system


def resized(motor, factor):
    """A copy with every length of a motor changed alike."""
    motor = copy.deepcopy(motor)
    for group in (motor["geometry"], *motor["magnets"].values()):
        for name in group:
            units = POSITIVE.get(name) or SIGNED[name]
            group[name] *= factor if units is LENGTH else factor**2 if units is AREA else 1
    return motor


def steel_facts(steel):
    h, b = np.array(steel["magnetization_curve"]).T
    return {"B_at_10_kA_per_m_T": float(np.interp(1e4, h, b)), "end_slope_over_mu0": float((b[-1] - b[-2]) / (h[-1] - h[-2]) / MU0)}
