"""Magnetic field solver, checked on problems with exact answers."""
import math

from scipy.integrate import quad
from scipy.optimize import brentq

from tests import materials as mat
from tests.radial import MU0, RadialField
from tests.spec import PhysicsTest, absolute, rel, scaled
from tests.thesis import BENCHMARK

OUTER = 0.05


def wire(current=100.0, radius=0.005, mu=MU0):
    return {"B_inside_T": mu * current * 0.0025 / (2 * math.pi * radius**2),
            "B_outside_T": mu * current / (2 * math.pi * 0.02),
            "A_centre_Wb_per_m": mu * current / (2 * math.pi) * (math.log(OUTER / radius) + 0.5),
            "energy_J_per_m": mu * current**2 / (4 * math.pi) * (math.log(OUTER / radius) + 0.25)}


def wire_test():
    exact = wire()
    field = RadialField([(1e-6, 0.005, lambda r: 1 / MU0), (0.005, OUTER, lambda r: 1 / MU0)], 0)
    field.add_current_density(0, 0.005, 100 / (math.pi * 0.005**2))
    field.solve(outer_value=0.0)
    return PhysicsTest(
        id="field.round_wire", point=4, proves="Field, potential and energy of a wire in air",
        problem={"kind": "round_wire", "current_A": 100, "wire_radius_m": 0.005, "outer_radius_m": OUTER},
        exact=exact, tolerance={"B_inside_T": rel(5e-3), "B_outside_T": rel(1e-3),
                                "A_centre_Wb_per_m": rel(1e-3), "energy_J_per_m": rel(1e-3)},
        mistakes={"RMS current used as peak": wire(100 / math.sqrt(2)), "permeability 1 % high": wire(mu=1.01 * MU0),
                  "energy without the half": scaled(exact, 2, "energy_J_per_m"),
                  "current direction reversed": scaled(exact, -1, "A_centre_Wb_per_m")},
        second_method={"B_inside_T": -field.slope(0.0025), "B_outside_T": -field.slope(0.02),
                       "A_centre_Wb_per_m": field.potential(1e-6),
                       "energy_J_per_m": quad(lambda r: math.pi * r / MU0 * field.slope(r)**2, 1e-6, OUTER,
                                              limit=400, epsrel=1e-6)[0]}, second_tolerance=2e-3)


def permeable_ring_test():
    current, mur = 100.0, 1000.0
    exact = {"B_ring_T": MU0 * mur * current / (2 * math.pi * 0.025), "B_beyond_ring_T": MU0 * current / (2 * math.pi * 0.04)}
    layers = [(1e-6, 0.02, lambda r: 1 / MU0), (0.02, 0.03, lambda r: 1 / (MU0 * mur)), (0.03, OUTER, lambda r: 1 / MU0)]
    field = RadialField(layers, 0)
    field.add_current_density(0, 0.005, current / (math.pi * 0.005**2))
    field.solve(outer_value=0.0)
    return PhysicsTest(
        id="field.permeable_ring", point=4, proves="Fields jump correctly between air and steel of constant permeability",
        problem={"kind": "ring_around_wire", "current_A": current, "material": {"kind": "linear", "mu_r": mur}},
        exact=exact, tolerance={"B_ring_T": rel(2e-3), "B_beyond_ring_T": rel(2e-3)},
        mistakes={"steel treated as air": {"B_ring_T": exact["B_ring_T"] / mur},
                  "ring shields the field outside": {"B_beyond_ring_T": 0.0}},
        second_method={"B_ring_T": -field.slope(0.025), "B_beyond_ring_T": -field.slope(0.04)})


def cylinder_in_field(mur, applied=0.5, radius=0.01):
    k = (radius / OUTER)**2
    return {"B_inside_T": applied / ((1 + 1 / mur) / 2 + k * (1 - 1 / mur) / 2)}


def cylinder_in_field_test():
    exact = cylinder_in_field(50.0)
    layers = [(1e-7, 0.01, lambda r: 1 / (50 * MU0)), (0.01, OUTER, lambda r: 1 / MU0)]
    field = RadialField(layers, 1).solve(outer_value=0.5 * OUTER)
    return PhysicsTest(
        id="field.steel_cylinder_in_field", point=4, proves="A steel cylinder gathers an applied field by the right amount",
        problem={"kind": "cylinder_in_field", "applied_B_T": 0.5, "cylinder_radius_m": 0.01, "outer_radius_m": OUTER,
                 "material": {"kind": "linear", "mu_r": 50}},
        exact=exact, tolerance={"B_inside_T": rel(1e-3)},
        mistakes={"cylinder ignored": {"B_inside_T": 0.5}, "outer boundary treated as infinitely far":
                  {"B_inside_T": 0.5 * 2 * 50 / 51}},
        second_method={"B_inside_T": field.potential(0.005) / 0.005})


def self_field_factor(radius=0.01):
    k = (radius / OUTER)**2
    return (1 + k) / (1 - k)


def magnet_cylinder(remanence, mur):
    inside = remanence / (1 + mur * self_field_factor())
    return {"B_inside_T": inside, "H_inside_A_per_m": -inside * self_field_factor() / MU0}


def magnet_cylinder_test():
    exact = magnet_cylinder(1.0, 1.1)
    layers = [(1e-7, 0.01, lambda r: 1 / (1.1 * MU0)), (0.01, OUTER, lambda r: 1 / MU0)]
    field = RadialField(layers, 1)
    field.add_sheet(0.01, 1.0 / (1.1 * MU0))
    field.solve(outer_value=0.0)
    second = field.potential(0.005) / 0.005
    return PhysicsTest(
        id="field.magnet_cylinder", point=4, proves="A magnet in air has the right field and self-demagnetizing field",
        problem={"kind": "magnet_cylinder", "cylinder_radius_m": 0.01, "outer_radius_m": OUTER,
                 "material": {"kind": "linear_magnet", "remanence_T": 1.0, "mu_r": 1.1}},
        exact=exact, tolerance={"B_inside_T": rel(1e-3), "H_inside_A_per_m": rel(1e-3)},
        mistakes={"magnetization reversed": scaled(exact, -1), "remanence used as magnetization in A/m":
                  scaled(exact, MU0), "recoil permeability ignored": magnet_cylinder(1.0, 1.0)},
        second_method={"B_inside_T": second, "H_inside_A_per_m": (second - 1.0) / (1.1 * MU0)})


def bent_magnet_cylinder_test():
    factor = self_field_factor(0.02)
    h = brentq(lambda x: mat.magnet_b(x) + MU0 * x / factor, -4e5, 0)
    exact = {"B_inside_T": mat.magnet_b(h), "H_inside_A_per_m": h}
    low, high = 0.0, 1.0
    for _ in range(60):
        b = (low + high) / 2
        low, high = (b, high) if mat.magnet_b(-b * factor / MU0) > b else (low, b)
    straight = 1.0 / (1 + 1.1 * factor)
    return PhysicsTest(
        id="field.bent_magnet_cylinder", point=4, proves="A magnet past the bend in its curve settles at the right point",
        problem={"kind": "magnet_cylinder", "cylinder_radius_m": 0.02, "outer_radius_m": OUTER,
                 "material": mat.MAGNET},
        exact=exact, tolerance={"B_inside_T": rel(2e-3), "H_inside_A_per_m": rel(2e-3)},
        mistakes={"bend ignored, straight line extended":
                  {"B_inside_T": straight, "H_inside_A_per_m": -straight * factor / MU0}},
        second_method={"B_inside_T": low, "H_inside_A_per_m": -low * factor / MU0})


def saturating_ring_test(current, label):
    def h(radius):
        return current / (2 * math.pi * radius)

    exact = {"B_inner_T": mat.steel_b(h(0.021)), "B_outer_T": mat.steel_b(h(0.029)),
             "flux_Wb_per_m": quad(lambda r: mat.steel_b(h(r)), 0.02, 0.03, epsabs=0, epsrel=1e-10)[0]}
    steps = 20000
    midpoint = sum(mat.steel_b(h(0.02 + 0.01 * (i + 0.5) / steps)) for i in range(steps)) * 0.01 / steps
    linear = MU0 * mat.STEEL["initial_permeability"]
    return PhysicsTest(
        id=f"field.saturating_ring_{label}", point=4, proves=f"Steel follows its B-H curve when driven {label.replace('_', ' ')}",
        problem={"kind": "ring_around_wire", "current_A": current, "material": mat.STEEL},
        exact=exact, tolerance={"B_inner_T": rel(3e-3), "B_outer_T": rel(3e-3), "flux_Wb_per_m": rel(1e-3)},
        mistakes={"saturation ignored": {"B_inner_T": linear * h(0.021), "B_outer_T": linear * h(0.029)},
                  "units of H off by 1000": {"B_inner_T": mat.steel_b(h(0.021) / 1000)}},
        second_method={"flux_Wb_per_m": midpoint})


def toroid_magnet_test(current, label):
    def h(radius):
        return -current / (2 * math.pi * radius)

    exact = {"B_inner_T": mat.magnet_b(h(0.021)), "B_outer_T": mat.magnet_b(h(0.029))}
    recoil = MU0 * mat.MAGNET["recoil_permeability"]
    mistakes = {"opposing current treated as helping": {"B_inner_T": mat.magnet_b(-h(0.021))}}
    if label == "past_the_bend":
        mistakes["bend ignored"] = {"B_inner_T": 1.0 + recoil * h(0.021)}
    return PhysicsTest(
        id=f"field.ring_magnet_{label}", point=4, proves=f"A ring magnet opposed by current sits {label.replace('_', ' ')}",
        problem={"kind": "ring_around_wire", "current_A": -current, "material": mat.MAGNET, "magnetized": "around"},
        exact=exact, tolerance={"B_inner_T": rel(2e-3), "B_outer_T": rel(2e-3)}, mistakes=mistakes)


def tangent_test(b, label):
    h = field_strength(b)
    along, across = 1 / mat.steel_db_dh(h), h / b
    exact = {"dHx_dBx": along, "dHy_dBy": across, "dHx_dBy": 0.0}
    step = 1e-4 * b
    return PhysicsTest(
        id=f"field.steel_derivative_{label}", point=4,
        proves=f"Automatic differentiation gives the exact slope of the steel curve at {b} T",
        problem={"kind": "steel_tangent", "B_T": [b, 0.0], "material": mat.STEEL, "compare": ["dual", "hand_coded"]},
        exact=exact, tolerance={"dHx_dBx": rel(1e-8), "dHy_dBy": rel(1e-8), "dHx_dBy": absolute(1e-8 * across)},
        mistakes={"slope of the curve left out": {"dHx_dBx": across}, "slope added in both directions": {"dHy_dBy": along}},
        second_method={"dHx_dBx": (field_strength(b + step) - field_strength(b - step)) / (2 * step)},
        second_tolerance=1e-5)


def field_strength(b):
    return brentq(lambda h: mat.steel_b(h) - b, 0, 1e8, xtol=1e-12, rtol=1e-14)


def behaviour_tests():
    yield PhysicsTest(
        id="field.no_source_no_field", point=4, proves="With no current and no magnet, nothing appears",
        problem={"kind": "round_wire", "current_A": 0, "wire_radius_m": 0.005, "outer_radius_m": OUTER},
        exact={"B_max_T": 0.0}, tolerance={"B_max_T": absolute(1e-14)},
        mistakes={"leftover field": {"B_max_T": 1e-9}}, source="physical law")
    yield PhysicsTest(
        id="field.flux_conserved", point=4, proves="Flux entering any closed loop leaves it",
        problem={"kind": "motor_open_circuit", "motor": BENCHMARK, "loops": 20}, exact={"worst_net_flux_share": 0.0},
        tolerance={"worst_net_flux_share": absolute(1e-10)},
        mistakes={"0.1 % of flux lost": {"worst_net_flux_share": 1e-3}}, source="physical law")
    yield PhysicsTest(
        id="field.current_law", point=4, proves="H around a closed loop equals the current inside it",
        problem={"kind": "motor_loaded", "motor": BENCHMARK, "loops": "each slot"}, exact={"worst_current_error_share": 0.0},
        tolerance={"worst_current_error_share": absolute(1e-2)},
        mistakes={"one slot has the wrong turns": {"worst_current_error_share": 1 / 6}}, source="physical law")
    yield PhysicsTest(
        id="field.sources_add_up", point=4, proves="In linear materials, magnet field plus current field equals both together",
        problem={"kind": "motor_superposition", "motor": BENCHMARK, "steel": {"kind": "linear", "mu_r": 1000}},
        exact={"largest_difference_share": 0.0}, tolerance={"largest_difference_share": absolute(1e-9)},
        mistakes={"magnet counted twice": {"largest_difference_share": 1.0}}, source="physical law")
    yield PhysicsTest(
        id="field.reversing_sources_reverses_field", point=4, proves="Reversing magnets and currents reverses the field, even in saturated steel",
        problem={"kind": "motor_reversed", "motor": BENCHMARK}, exact={"largest_difference_share": 0.0},
        tolerance={"largest_difference_share": absolute(1e-8)},
        mistakes={"B-H curve not symmetric": {"largest_difference_share": 1e-3}}, source="physical law")
    yield PhysicsTest(
        id="field.finer_mesh_same_answer", point=4, proves="Halving the mesh size does not change the airgap field",
        problem={"kind": "motor_refinement", "motor": BENCHMARK}, exact={"airgap_B_change_share": 0.0},
        tolerance={"airgap_B_change_share": absolute(5e-3)},
        mistakes={"mesh too coarse": {"airgap_B_change_share": 0.02}}, source="numerical requirement, my limit")
    for name, proves, limit in (("shaft", "Treating the shaft as a flux wall gives the same airgap field as an air-filled shaft", 1e-3),
                                ("stator_edge", "Holding all flux inside the stator gives the same airgap field as a wide ring of air around it", 1e-3)):
        yield PhysicsTest(
            id=f"boundary.{name}", point=4, proves=proves, problem={"kind": f"motor_boundary_{name}", "motor": BENCHMARK},
            exact={"airgap_B_change_share": 0.0}, tolerance={"airgap_B_change_share": absolute(limit)},
            mistakes={"the boundary matters": {"airgap_B_change_share": 0.01}}, source="tests the boundaries chosen at point 1; the limit is my pick")
    yield PhysicsTest(
        id="boundary.pole_sides", point=4, proves="The field on one pole side is exactly the reverse of the other side",
        problem={"kind": "motor_open_circuit", "motor": BENCHMARK, "report": "pole_sides"}, exact={"largest_side_mismatch_share": 0.0},
        tolerance={"largest_side_mismatch_share": absolute(1e-10)},
        mistakes={"sides tied with the wrong sign": {"largest_side_mismatch_share": 2.0}}, source="symmetry")
    for scale in (0, 1, 3):
        yield PhysicsTest(
            id=f"field.converges_at_{scale}x_peak_current", point=4,
            proves=f"The solver settles at {scale} times the 717 A peak current",
            problem={"kind": "motor_loaded", "motor": BENCHMARK, "current_A": 717 * scale},
            exact={"converged": 1, "steps_over_25": 0, "energy_balance_error_share": 0.0},
            tolerance={"converged": absolute(0), "steps_over_25": absolute(0), "energy_balance_error_share": absolute(1e-6)},
            mistakes={"gave up but still reported a field": {"converged": 0}, "crawling": {"steps_over_25": 10},
                      "stopped early": {"energy_balance_error_share": 1e-4}}, source="numerical requirement, my limit")
    yield PhysicsTest(
        id="field.newton_speeds_up", point=4, proves="Error falls quadratically near the answer, as it must with a correct derivative",
        problem={"kind": "ring_around_wire", "current_A": 2000, "material": mat.STEEL, "report": "newton_order"},
        exact={"newton_order": 2.0}, tolerance={"newton_order": absolute(0.3)},
        mistakes={"derivative wrong, only linear speed": {"newton_order": 1.0}}, source="Newton's method theory")


def tests():
    yield wire_test()
    yield permeable_ring_test()
    yield cylinder_in_field_test()
    yield magnet_cylinder_test()
    yield bent_magnet_cylinder_test()
    yield saturating_ring_test(20.0, "gently")
    yield saturating_ring_test(500.0, "to_the_knee")
    yield saturating_ring_test(20000.0, "deep_into_saturation")
    yield toroid_magnet_test(10000.0, "before_the_bend")
    yield toroid_magnet_test(23000.0, "past_the_bend")
    for b, label in ((0.5, "low"), (1.6, "knee"), (2.2, "saturated")):
        yield tangent_test(b, label)
    yield from behaviour_tests()
