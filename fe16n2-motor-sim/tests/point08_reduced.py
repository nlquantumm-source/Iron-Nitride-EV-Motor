"""Points 7 and 8, closed-form reduced model: the thesis's design equations, checked by a second route and later against the field solver."""
import math

import numpy as np

from tests import thesis
from tests.radial import MU0
from tests.spec import PhysicsTest, absolute, rel, scaled

FLUX, L_D, L_Q, CURRENT = 0.05, 0.12e-3, 0.30e-3, 555.0  # made-up round values, used only to test formulas


def torque(gamma):
    """Eq. (8), with the 3/2 that the thesis prints as 2/3."""
    return 1.5 * thesis.PAIRS * CURRENT * (FLUX * math.cos(gamma) - (L_D - L_Q) * CURRENT * math.cos(gamma) * math.sin(gamma))


def slot_mmf_fundamental(turns, current):
    """Second route to Eq. (18): add up the ampere-turns slot by slot and take the first harmonic."""
    conductors = 2 * turns / 16
    phases = [(math.cos(2 * math.pi * k / 3), k) for k in range(3)]
    belt = [(0, 1), (0, 1), (2, -1), (2, -1), (1, 1), (1, 1)]
    slots = [sign * phases[phase][0] * conductors * current for phase, sign in belt]
    slots = np.array(slots + [-value for value in slots])
    angles = np.radians(30 * np.arange(12))
    return abs(np.sum(slots * np.exp(-1j * angles))) / math.pi


def tests():
    yoke = {"yoke_mm": 117.5 / 4 * 1.1 * 0.8 * 0.48, "tooth_mm": 2 * math.pi * 117.5 / 48 * 0.9 * 0.8 * 0.48}
    yield PhysicsTest(
        id="reduced.stator_sizes", point=8, proves="Eqs. (12) and (13) give the stator that the thesis drew",
        problem={"kind": "design_equations", "outer_radius_mm": 117.5, "pole_pairs": 4, "slots_per_pole_phase": 2, "x": 0.8, "b": 0.48,
                 "yoke_factor": 1.1, "tooth_factor": 0.9}, exact=yoke, tolerance={name: rel(1e-9) for name in yoke},
        mistakes={"230 mm stator": scaled(yoke, 115 / 117.5), "diameter used": scaled(yoke, 2), "tooth factor left out": {"tooth_mm": yoke["tooth_mm"] / 0.9}},
        second_method={"yoke_mm": 12.35, "tooth_mm": 2 * math.pi * 95.3 / 48 - 7.2}, second_tolerance=0.01,
        source="Eqs. (12), (13); second method is the drawing in Fig. 6.13")
    mmf = 3 / math.pi * thesis.winding_factor() * 16 / 4 * CURRENT
    pitch = 2 * math.pi * 0.0931 / thesis.POLES
    exact = {"mmf_A": mmf, "loading_A_per_m": math.pi / 2 * mmf / pitch}
    yield PhysicsTest(
        id="reduced.opposing_load", point=8, proves="Eq. (18) turns opposing current into the right magnetic load",
        problem={"kind": "electric_loading", "series_turns": 16, "pole_pairs": 4, "winding_factor": thesis.winding_factor(), "d_current_A": CURRENT,
                 "pole_pitch_m": pitch}, exact=exact, tolerance={name: rel(1e-9) for name in exact},
        mistakes={"RMS current used": scaled(exact, 1 / math.sqrt(2)), "winding factor left out": scaled(exact, 1 / thesis.winding_factor()),
                  "poles used as pole pairs": scaled(exact, 0.5)},
        second_method={"mmf_A": slot_mmf_fundamental(16, CURRENT)}, second_tolerance=1e-9, source="Eq. (18)")
    span, airgap, insulation, width, remanence, limit = math.radians(60), 0.7e-3, 15.4e-3, 30e-3, 1.2, 0.3
    no_load = 1 / (1 + width / insulation * airgap / pitch * 2 * math.pi / span * math.sin(span / 2))
    withstand = math.pi / 4 * remanence / MU0 * insulation / (pitch / 2) * (1 - limit / no_load)
    exact = {"no_load_share": no_load, "withstand_A_per_m": withstand}
    yield PhysicsTest(
        id="reduced.magnet_withstand", point=8, proves="Eqs. (16) and (17) give the load at which a magnet starts to lose strength",
        problem={"kind": "magnet_withstand", "layer_width_m": width, "insulation_m": insulation, "airgap_m": airgap, "pole_pitch_m": pitch,
                 "slot_span_rad": span, "remanence_T": remanence, "lowest_safe_share": limit, "top_mmf_level": 1.0},
        exact=exact, tolerance={name: rel(1e-9) for name in exact},
        mistakes={"insulation per pole pitch, not half of it": {"withstand_A_per_m": withstand / 2}, "limit in tesla, not as a share": {"withstand_A_per_m": withstand * 1.1},
                  "airgap ignored": {"no_load_share": 1.0}}, source="Eqs. (16), (17)")
    slope = L_D - L_Q
    sine = (-FLUX + math.sqrt(FLUX**2 + 8 * (slope * CURRENT)**2)) / (4 * -slope * CURRENT)
    best = math.asin(sine)
    angles = np.linspace(0, math.pi / 2, 200001)
    scanned = float(angles[np.argmax([torque(a) for a in angles])])
    exact = {"best_angle_deg": math.degrees(best), "torque_Nm": torque(best)}
    yield PhysicsTest(
        id="reduced.best_current_angle", point=8, proves="The closed form finds the current angle with the most torque",
        problem={"kind": "best_current_angle", "flux_Wb": FLUX, "Ld_H": L_D, "Lq_H": L_Q, "current_A": CURRENT, "pole_pairs": 4},
        exact=exact, tolerance={"best_angle_deg": absolute(1e-6), "torque_Nm": rel(1e-9)},
        mistakes={"2/3 as printed in the thesis": {"torque_Nm": exact["torque_Nm"] * 4 / 9}, "reluctance torque ignored": {"best_angle_deg": 0.0},
                  "angle from the d axis": {"best_angle_deg": 90 - math.degrees(best)}},
        second_method={"best_angle_deg": math.degrees(scanned), "torque_Nm": torque(scanned)}, second_tolerance=1e-4, source="Eq. (8), corrected from 2/3 to 3/2")
    exact = {"steady_short_circuit_A": FLUX / L_D}
    yield PhysicsTest(
        id="reduced.steady_short_circuit", point=8, proves="Shorted windings settle at the current that cancels the magnet flux",
        problem={"kind": "steady_short_circuit", "flux_Wb": FLUX, "Ld_H": L_D}, exact=exact, tolerance={"steady_short_circuit_A": rel(1e-9)},
        mistakes={"Lq used": {"steady_short_circuit_A": FLUX / L_Q}}, second_method={"steady_short_circuit_A": float(np.linalg.solve(
            [[1e-9, -1e4 * L_Q], [1e4 * L_D, 1e-9]], [0, -1e4 * FLUX])[0] * -1)}, second_tolerance=1e-6, source="voltage equations with zero voltage")
    yield PhysicsTest(
        id="reduced.agrees_with_field_solver", point=8, proves="The closed-form model lands near the field solver before any calibration",
        problem={"kind": "motor_reduced_against_field", "motor": thesis.BENCHMARK}, exact={"torque_ratio": 1.0, "open_circuit_flux_ratio": 1.0},
        tolerance={"torque_ratio": rel(0.15), "open_circuit_flux_ratio": rel(0.15)},
        mistakes={"saturation ignored": {"torque_ratio": 1.4}, "bridge leakage ignored": {"open_circuit_flux_ratio": 1.25}}, source="my pick: 15 % before calibration")
    exact = {"Ld_ratio": 1.0, "Lq_ratio": 1.0}
    yield PhysicsTest(
        id="reduced.linear_inductances", point=8, proves="With steel that never saturates, the closed-form model and the field solver agree on the inductances",
        problem={"kind": "motor_reduced_linear", "motor": thesis.BENCHMARK, "permeability": 1e4, "current_A": 100.0},
        exact=exact, tolerance={name: rel(0.02) for name in exact},
        mistakes={"slot leakage left out": scaled(exact, 0.945), "slot openings ignored in the airgap": scaled(exact, 1.05)}, source="my pick: 2 %")
