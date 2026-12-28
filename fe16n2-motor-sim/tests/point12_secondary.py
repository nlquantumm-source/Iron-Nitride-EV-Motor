"""Points 11 and 12, other physics and limits: rotor stress, heat, losses, voltage and current limits."""
import math

import numpy as np
from scipy.integrate import quad, solve_bvp

from tests import thesis
from tests.spec import PhysicsTest, absolute, rel, scaled

SPEED = 15000 * 2 * math.pi / 60
DENSITY, POISSON = 7600.0, 0.3


def disc_stress(hole, rim, speed=SPEED):
    """Hoop stress at the inner edge of a thin spinning disc; a solid disc has half of the pinhole value."""
    if hole == 0:
        return DENSITY * speed**2 * rim**2 * (3 + POISSON) / 8
    return DENSITY * speed**2 / 4 * ((3 + POISSON) * rim**2 + (1 - POISSON) * hole**2)


def disc_stress_numeric(hole, rim):
    def slopes(r, y):
        radial, hoop = y
        d_radial = (hoop - radial) / r - DENSITY * SPEED**2 * r
        return np.vstack([d_radial, POISSON * d_radial + (1 + POISSON) * (radial - hoop) / r])

    r = np.linspace(hole, rim, 200)
    ends = (lambda a, b: np.array([a[0], b[0]])) if hole > 1e-3 else (lambda a, b: np.array([a[0] - a[1], b[0]]))
    solution = solve_bvp(slopes, ends, r, np.full((2, r.size), 1e8), tol=1e-8, max_nodes=100000)
    return float(solution.y[1][0])


def layer_factor(height, width_share, layers, frequency, resistivity):
    """Dowell's exact answer for flat conductors stacked in a slot, all carrying the same current: loss over the loss of steady current."""
    x = height * math.sqrt(width_share * math.pi * frequency * 4e-7 * math.pi / resistivity)
    skin = x * (math.sinh(2 * x) + math.sin(2 * x)) / (math.cosh(2 * x) - math.cos(2 * x))
    near = 2 * x * (math.sinh(x) - math.sin(x)) / (math.cosh(x) + math.cos(x))
    return skin + (layers**2 - 1) / 3 * near


def layer_factor_numeric(height, width_share, layers, frequency, resistivity):
    """The same from the diffusion equation in each layer, with the slot field that the layers below it leave."""
    k2 = 2j * math.pi * frequency * 4e-7 * math.pi * width_share / resistivity
    x = np.linspace(0, height, 4001)
    k, total = np.sqrt(k2), 0.0
    for below in range(layers):
        field = (below * np.sinh(k * (height - x)) + (below + 1) * np.sinh(k * x)) / np.sinh(k * height)
        density = np.gradient(field, x, edge_order=2)
        total += np.trapezoid(abs(density)**2, x) * height
    return total / layers


def tests():
    for name, hole in (("ring", 0.030), ("solid", 0.0)):
        exact = {"largest_stress_Pa": disc_stress(hole, 0.0931)}
        yield PhysicsTest(
            id=f"stress.spinning_{name}", point=12, proves=f"Stress in a spinning {name} at 15,000 rpm",
            problem={"kind": "spinning_disc", "hole_m": hole, "rim_m": 0.0931, "rpm": 15000, "density": DENSITY, "poisson": POISSON},
            exact=exact, tolerance={"largest_stress_Pa": rel(0.01)},
            mistakes={"rpm used as rad/s": {"largest_stress_Pa": disc_stress(hole, 0.0931, 15000)},
                      "diameter used as radius": {"largest_stress_Pa": disc_stress(2 * hole, 0.1862)},
                      "10,000 rpm used": scaled(exact, (10 / 15)**2)},
            second_method={"largest_stress_Pa": disc_stress_numeric(max(hole, 1e-5), 0.0931)}, second_tolerance=2e-3)
    heat, conductivity, half = 1e5, 9.0, 0.01
    exact = {"hottest_rise_K": heat * half**2 / (2 * conductivity)}
    yield PhysicsTest(
        id="heat.slab", point=12, proves="Temperature rise in a slab that makes its own heat",
        problem={"kind": "heated_slab", "heat_W_per_m3": heat, "conductivity": conductivity, "half_thickness_m": half},
        exact=exact, tolerance={"hottest_rise_K": rel(1e-3)},
        mistakes={"full thickness used": scaled(exact, 4), "half left out": scaled(exact, 2)},
        second_method={"hottest_rise_K": quad(lambda x: heat * x / conductivity, 0, half)[0]})
    thickness, resistivity, peak, frequency = 0.27e-3, 0.5e-6, 1.5, 200.0
    exact = {"loss_W_per_m3": (math.pi * frequency * peak * thickness)**2 / (6 * resistivity)}
    omega = 2 * math.pi * frequency
    yield PhysicsTest(
        id="loss.eddy_in_sheet", point=12, proves="Eddy current loss in a thin sheet, the basis for steel and magnet loss",
        problem={"kind": "eddy_sheet", "thickness_m": thickness, "resistivity_ohm_m": resistivity, "peak_B_T": peak, "frequency_Hz": frequency},
        exact=exact, tolerance={"loss_W_per_m3": rel(0.01)},
        mistakes={"RMS field used as peak": scaled(exact, 0.5), "rad/s used as Hz": scaled(exact, (2 * math.pi)**2),
                  "mechanical frequency used": scaled(exact, 1 / 16)},
        second_method={"loss_W_per_m3": quad(lambda x: (omega * peak * x)**2 / (2 * resistivity), -thickness / 2, thickness / 2)[0] / thickness})
    exact = {"loss_W": 3 * 267.0**2 * 0.010}
    yield PhysicsTest(
        id="loss.copper", point=12, proves="Copper loss uses RMS current in all three phases",
        problem={"kind": "copper_loss", "rms_current_A": 267, "phase_resistance_ohm": 0.010}, exact=exact,
        tolerance={"loss_W": rel(1e-9)}, mistakes={"peak current used": scaled(exact, 2), "one phase only": scaled(exact, 1 / 3)},
        second_method={"loss_W": sum(quad(lambda t, k=k: 2 * 267**2 * 0.010 * math.sin(2 * math.pi * (t - k / 3))**2, 0, 1)[0] for k in range(3))})
    exact = {f"W_per_kg_at_{str(b).replace('.', '_')}_T": 0.01196 * 400**1.1147 * b**1.784 + 2.8613e-5 * (400 * b)**2 for b in (0.5, 1.0, 1.5)}
    yield PhysicsTest(
        id="loss.steel", point=12, proves="Steel loss follows the thesis's formula and agrees with the maker's datasheet",
        problem={"kind": "steel_loss", "material": "NO27", "frequency_Hz": 400, "peak_B_T": [0.5, 1.0, 1.5]}, exact=exact,
        tolerance={name: rel(1e-9) for name in exact},
        mistakes={"exponents swapped": {"W_per_kg_at_0_5_T": 0.01196 * 400**1.784 * 0.5**1.1147}, "eddy part left out": {"W_per_kg_at_1_5_T": 0.01196 * 400**1.1147 * 1.5**1.784}},
        second_method=dict(zip(exact, (3.93, 13.1, 31.0))), second_tolerance=0.08, source="Eq. (10) and Table 3.1; datasheet as second method")
    k, alpha, beta = 0.01196, 1.1147, 1.784
    ki = k / ((2 * math.pi)**(alpha - 1) * quad(lambda t: abs(math.cos(t))**alpha * 2**(beta - alpha), 0, 2 * math.pi, points=[math.pi / 2, 3 * math.pi / 2])[0])
    # Up from -1 to 1 T with a step back from 0.5 to 0.1 T on the way, then down: a large loop of 2 T and a small one of 0.4 T, all at 4.8 T per period.
    slope, large, small = 4.8, 4.0 / 4.8, 0.8 / 4.8
    zigzag = [-1, 0.5, 0.1, 1.0, -1]
    exact = {"sine_W_per_kg": k * 1.2**beta, "zigzag_W_per_kg": ki * slope**alpha * (large * 2**(beta - alpha) + small * 0.4**(beta - alpha))}
    yield PhysicsTest(
        id="loss.hysteresis_loops", point=12, proves="Hysteresis loss counts the large loop and each small loop of a field that is not a sine",
        problem={"kind": "hysteresis_loops", "material": "NO27", "frequency_Hz": 1, "sine_T": 1.2, "corners_T": zigzag}, exact=exact,
        tolerance={"sine_W_per_kg": rel(2e-3), "zigzag_W_per_kg": rel(1e-6)},
        mistakes={"small loop counted as large": {"zigzag_W_per_kg": ki * slope**alpha * 2**(beta - alpha)}, "small loop left out": {"zigzag_W_per_kg": ki * slope**alpha * 2**(beta - alpha) * large}},
        source="improved generalized Steinmetz equation, the method in SyR-e's published code")
    yield PhysicsTest(
        id="loss.even_rotor_steps", point=12, proves="Rotor positions for the iron loss fill 60 electrical degrees evenly, and a number that cannot is refused",
        problem={"kind": "rotor_steps", "positions": 15, "uneven_positions": 20}, exact={"largest_gap_deg": 4.0, "smallest_gap_deg": 4.0, "uneven_refused": 1},
        tolerance={"largest_gap_deg": absolute(1e-9), "smallest_gap_deg": absolute(1e-9), "uneven_refused": absolute(0)},
        mistakes={"last gap too wide": {"largest_gap_deg": 9.3}, "uneven number accepted": {"uneven_refused": 0}},
        source="geometry. A run with 20 positions left a wide last gap and gave 2,750 W in place of 2,300 W")
    yield PhysicsTest(
        id="loss.settled", point=12, proves="The iron loss no longer changes when the rotor is stopped at more positions or the mesh is changed",
        problem={"kind": "loss_settled", "motor": thesis.MAIN, "d_A": -205.0, "q_A": 23.541, "finer_positions": 45, "other_fineness": 0.5},
        exact={"change_with_positions_share": 0.0, "change_with_mesh_share": 0.0},
        tolerance={"change_with_positions_share": absolute(0.015), "change_with_mesh_share": absolute(0.015)},
        mistakes={"10 positions": {"change_with_positions_share": 0.031}, "mesh too coarse": {"change_with_mesh_share": 0.05}},
        source="numerical requirement, my limit")
    sine, factor = k * 0.2**beta, 1 + 0.65 * 1.0**2.1  # a field that swings by 0.2 T around a steady 1 T
    exact = {"stator_W_per_kg": factor * sine, "rotor_W_per_kg": sine}
    yield PhysicsTest(
        id="loss.raise_as_in_syre", point=12, proves="SyR-e's raise for a steady field acts on the stator's large loops and not on the rotor's",
        problem={"kind": "raised_hysteresis", "material": "NO27", "frequency_Hz": 1, "steady_T": 1.0, "swing_T": 0.2}, exact=exact, tolerance={name: rel(2e-3) for name in exact},
        mistakes={"rotor raised too": {"rotor_W_per_kg": factor * sine}}, source="SyR-e release 3.5: simulate_xdeg.m sets the stator field bs to zero on rotor steel, and evalIronLossFEMM.m raises the rotor's large loop with bs")
    exact = {"d_A": -30.0, "q_A": 40.0}
    yield PhysicsTest(
        id="loss.iron_current", point=12, proves="The current that feeds the iron loss is added to the winding current, in phase with the voltage",
        problem={"kind": "winding_current", "d_A": -30.0, "q_A": 30.0, "flux_d_Vs": 0.1, "flux_q_Vs": 0.0, "omega_rad_s": 1000.0, "iron_loss_W": 1500.0}, exact=exact,
        tolerance={name: rel(1e-9) for name in exact}, mistakes={"iron current left out": {"q_A": 30.0}, "against the wrong axis": {"d_A": -20.0, "q_A": 30.0}}, source="closed form; SyR-e calcTnPoint.m, step 5")
    exact = {"largest_stress_Pa": disc_stress(0.030, 0.0931)}
    yield PhysicsTest(
        id="stress.one_pole", point=12, proves="One pole on sliding sides carries the same stress as the whole spinning ring",
        problem={"kind": "spinning_disc", "hole_m": 0.030, "rim_m": 0.0931, "rpm": 15000, "density": DENSITY, "poisson": POISSON, "part": "pole"},
        exact=exact, tolerance={"largest_stress_Pa": rel(0.01)}, mistakes={"sides left loose": scaled(exact, 0.5), "sides clamped": scaled(exact, 1.3)})
    exact = {"stress_change_share": 0.0, "force_error_share": 0.0}
    yield PhysicsTest(
        id="stress.main_rotor_mesh", point=12, proves="The rotor's largest stress no longer changes with a finer mesh, and the forces on it balance",
        problem={"kind": "rotor_stress_checks", "motor": thesis.MAIN, "rpm": 15000}, exact=exact,
        tolerance={"stress_change_share": absolute(0.03), "force_error_share": absolute(0.01)},
        mistakes={"sharp corners in the mesh": {"stress_change_share": 0.2}, "magnets without weight": {"force_error_share": 0.1}}, source="my pick: 3 % and 1 %")
    exact = {"ribs_above_yield": 0}
    yield PhysicsTest(
        id="stress.main_rotor_ribs", point=12, proves="At 15,000 rpm the average stress across every radial rib of the main rotor stays below the steel's yield strength",
        problem={"kind": "rib_stress", "motor": thesis.MAIN, "rpm": 15000, "yield_Pa": thesis.YIELD}, exact=exact, tolerance={"ribs_above_yield": absolute(0)},
        mistakes={"rib of half the width": {"ribs_above_yield": 1}}, source="420 MPa, Fig. 3.5; SyR-e sizes the ribs by their average stress")
    shape = {"height_m": 2.1e-3, "width_share": 0.78, "layers": 6, "frequency_Hz": 641.5, "resistivity_ohm_m": 1.84e-8}
    exact = {"loss_ratio": layer_factor(*shape.values())}
    yield PhysicsTest(
        id="loss.stacked_conductors", point=12, proves="Extra loss of alternating current in stacked pins matches the exact answer",
        problem={"kind": "conductor_layers", **shape}, exact=exact, tolerance={"loss_ratio": rel(1e-6)},
        mistakes={"only the skin effect": {"loss_ratio": layer_factor(2.1e-3, 0.78, 1, 641.5, 1.84e-8)}, "mechanical frequency": {"loss_ratio": layer_factor(2.1e-3, 0.78, 6, 641.5 / 4, 1.84e-8)}},
        second_method={"loss_ratio": layer_factor_numeric(*shape.values())}, second_tolerance=1e-4)
    steady, extra = thesis.L95_COPPER_LOSS
    exact = {"steady_loss_W": steady, "extra_loss_W": extra}
    yield PhysicsTest(
        id="loss.thesis_copper", point=12, proves="Copper loss of the 95 mm NdFeB motor at 572 A and 9,623 rpm matches the thesis",
        problem={"kind": "winding_losses", "motor": thesis.BENCHMARK, "length_m": 0.095, "copper_kg": 3.82, "current_A": 572, "speed_rpm": 9623}, exact=exact,
        tolerance={"steady_loss_W": rel(0.10), "extra_loss_W": rel(0.10)}, mistakes={"peak current used": scaled(exact, 2), "end turns count for the extra loss": scaled(exact, 2, "extra_loss_W")},
        source="Table 4.3. Limits are my picks. The pins' shape is not printed, see loss.eight_pins")
    exact = {"extra_over_steady": thesis.EIGHT_PIN_LOSS[1] / thesis.EIGHT_PIN_LOSS[0]}
    yield PhysicsTest(
        id="loss.eight_pins", point=12, proves="The pin shape that fits the 6-pin motor also gives the 8-pin motor's extra loss",
        problem={"kind": "winding_losses", "motor": thesis.BENCHMARK, "length_m": 0.145, "copper_kg": 4.74, "current_A": 572, "speed_rpm": 9623,
                 "winding": {"conductors_per_slot": 8, "conductor_area": 572 / math.sqrt(2) / 4 / 15e6, "parallel_paths": 4, "series_turns": 16}}, exact=exact,
        tolerance={"extra_over_steady": rel(0.10)}, mistakes={"pins in the slot's proportions": {"extra_over_steady": 1352 / 2240}},
        source="Tables 4.2, 4.3 and 4.5. The 8-pin motor was not used to choose the shape. The 10 % limit is my pick")
    for motor, points in thesis.EFFICIENCY.items():
        exact = {f"efficiency_{speed}_rpm_{torque}_Nm": value for (speed, torque), value in points.items()}
        yield PhysicsTest(
            id=f"loss.efficiency_{motor}", point=12, proves=f"Efficiency of {motor} at city and motorway speed matches SyR-e's",
            problem={"kind": "motor_efficiency", "motor": motor, "points": [list(point) for point in points], "supply_V": 400}, exact=exact,
            tolerance={name: absolute(0.01) for name in exact},
            mistakes={"iron loss left out": {name: 0.5 + value / 2 for name, value in exact.items()}, "loss of one pole": {name: 1 - (1 - value) / 8 for name, value in exact.items()}},
            source="Table 7.2; limit of 1 point is my pick")
    yield PhysicsTest(
        id="limits.operating_points", point=12, proves="No operating point needs more than 400 V, 555 A or the cap on opposing current",
        problem={"kind": "operating_points", "motor": thesis.MAIN, "highest_speed_rpm": 15000},
        exact={"points_above_400_V": 0, "points_above_555_A": 0, "points_above_cap": 0},
        tolerance={name: absolute(0) for name in ("points_above_400_V", "points_above_555_A", "points_above_cap")},
        mistakes={"voltage limit ignored": {"points_above_400_V": 3}, "total current ignored": {"points_above_555_A": 1},
                  "cap ignored at high speed": {"points_above_cap": 3}}, source="Table 4.1, Table 5.3 and Noah's decision on the controller")
