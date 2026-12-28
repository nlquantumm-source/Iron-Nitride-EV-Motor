"""Points 3 and 4, geometry and mesh of one pole of each thesis motor."""
import math

from tests import thesis
from tests.spec import PhysicsTest, absolute, rel


def ring(outer, inner):
    return math.pi * (outer**2 - inner**2) / thesis.POLES


def tests():
    rotor, bore, magnet = 0.0931, 0.0938, 443.58e-6
    exact = {"airgap_area_m2": ring(bore, rotor), "magnet_area_m2": magnet, "total_area_m2": ring(thesis.STATOR_RADIUS, thesis.SHAFT_RADIUS)}
    yield PhysicsTest(
        id="mesh.areas", point=4, proves="The meshed pole has the areas printed in the thesis",
        problem={"kind": "motor_mesh", "motor": thesis.MAIN}, exact=exact, tolerance={name: rel(2e-3) for name in exact},
        mistakes={"diameter used as radius": {name: 4 * exact[name] for name in ("airgap_area_m2", "total_area_m2")},
                  "one magnet of each V missing": {"magnet_area_m2": magnet / 2}, "230 mm stator": {"total_area_m2": ring(0.115, 0.030)},
                  "airgap 0.05 mm too wide": {"airgap_area_m2": ring(bore + 5e-5, rotor)}},
        second_method={"airgap_area_m2": 2 * math.pi / 8 * 0.09345 * 0.7e-3, "magnet_area_m2": 2 * (17.0 * 10.5 + 8.8 * 4.9) * 1e-6},
        source="Figs. 6.6 and 6.13, p. 64")
    counts = {"inverted_elements": 0, "unnamed_regions": 0, "unmatched_side_nodes": 0, "unmatched_gap_nodes": 0, "slots_in_pole": 6}
    for motor, (_, _, _, conductors, *_) in thesis.PRINTED.items():
        wanted = {**counts, "conductors_in_pole": 6 * conductors}
        yield PhysicsTest(
            id=f"mesh.sound_{motor}", point=4, proves="No inverted, unnamed or unmatched parts are in the mesh",
            problem={"kind": "motor_mesh", "motor": motor}, exact=wanted, tolerance={name: absolute(0) for name in wanted},
            mistakes={"one inverted element": {"inverted_elements": 1}, "one unnamed region": {"unnamed_regions": 1},
                      "pole sides do not line up": {"unmatched_side_nodes": 1},
                      "rotor and stator nodes do not line up": {"unmatched_gap_nodes": 1},
                      "wrong number of slots": {"slots_in_pole": 5}, "a conductor missing": {"conductors_in_pole": 6 * conductors - 1}},
            source="definition")
        yield PhysicsTest(
            id=f"mesh.same_as_file_{motor}", point=4, proves="Meshed magnet and steel areas equal the areas calculated from the system file",
            problem={"kind": "motor_mesh", "motor": motor}, exact={"magnet_area_error_share": 0.0, "iron_area_error_share": 0.0},
            tolerance={"magnet_area_error_share": absolute(1e-6), "iron_area_error_share": absolute(1e-3)},
            mistakes={"magnet 1 % large": {"magnet_area_error_share": 0.01}, "a pocket filled with steel": {"iron_area_error_share": 0.02}},
            source="definition")
    yield PhysicsTest(
        id="mesh.gap_nodes_even", point=4, proves="Airgap nodes are evenly spaced, so the rotor can turn node by node",
        problem={"kind": "motor_mesh", "motor": thesis.MAIN}, exact={"largest_spacing_error": 0.0},
        tolerance={"largest_spacing_error": absolute(1e-9)},
        mistakes={"uneven spacing": {"largest_spacing_error": 1e-6}}, source="definition")
