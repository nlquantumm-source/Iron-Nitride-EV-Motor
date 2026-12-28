"""Points 9 and 10, calibration: reproduce the NdFeB benchmark, tie the fast model to the field solver, infer the iron nitride curve."""
import math

import numpy as np

from tests import thesis
from tests.spec import PhysicsTest, absolute, rel, scaled


KNOWN = {"flux_Wb": 0.077, "inductance_H": 0.16e-3, "current_A": 555.0, "supply_V": 400.0, "pole_pairs": thesis.PAIRS}  # made-up round values


def known_torque_limit(speed):
    """A round motor (Ld = Lq) without resistance. Either the current and the voltage circle cross, or the voltage alone sets the limit."""
    flux, inductance, current = KNOWN["flux_Wb"], KNOWN["inductance_H"], KNOWN["current_A"]
    reach = KNOWN["supply_V"] / math.sqrt(3) / (thesis.PAIRS * speed * math.pi / 30)
    d = (reach**2 - flux**2 - (inductance * current)**2) / (2 * flux * inductance)
    q = math.sqrt(current**2 - d**2) if d > -flux / inductance else reach / inductance
    return 1.5 * thesis.PAIRS * flux * q


def scanned_torque_limit(speed):
    d, q = np.meshgrid(np.linspace(-555, 0, 2221), np.linspace(0, 555, 2221))
    linked = np.hypot(KNOWN["flux_Wb"] + KNOWN["inductance_H"] * d, KNOWN["inductance_H"] * q)
    allowed = (np.hypot(d, q) <= KNOWN["current_A"]) & (math.sqrt(3) * thesis.PAIRS * speed * math.pi / 30 * linked <= KNOWN["supply_V"])
    return 1.5 * thesis.PAIRS * KNOWN["flux_Wb"] * float(q[allowed].max())


def tests():
    exact = {f"torque_{speed}_rpm_Nm": known_torque_limit(speed) for speed in (10500, 11000, 13000, 15000)}
    yield PhysicsTest(
        id="limits.known_motor", point=10, proves="The search for the most torque within current and voltage finds the exact limit of a motor with a closed-form answer",
        problem={"kind": "known_motor_torque_limits", **KNOWN, "speeds_rpm": [10500, 11000, 13000, 15000]}, exact=exact,
        tolerance={name: rel(0.0005) for name in exact},
        mistakes={"search too coarse": scaled(exact, 0.99), "line voltage used as phase voltage": scaled(exact, 1.7)},
        second_method={f"torque_{speed}_rpm_Nm": scanned_torque_limit(speed) for speed in (10500, 13000)}, second_tolerance=5e-3)
    exact = {"torque_Nm": 304.0, "voltage_V": 400.0}
    yield PhysicsTest(
        id="benchmark.torque_and_voltage", point=10, proves="The NdFeB benchmark is reproduced at 717 A. This is the main gate",
        problem={"kind": "motor_performance", "motor": thesis.BENCHMARK, "current_A": 717, "speed_rpm": 5530, "temperature_C": 120}, exact=exact,
        tolerance={"torque_Nm": rel(0.05), "voltage_V": rel(0.05)},
        mistakes={"RMS current used as peak": scaled(exact, 0.75, "torque_Nm"), "one path instead of two": scaled(exact, 2, "voltage_V"),
                  "phase voltage reported": scaled(exact, 3**-0.5, "voltage_V")}, source="Table 4.8, Table 7.1; speed read from Fig. 7.2a. The magnet temperature is not stated; Noah accepted 120 degC on 2026-12-26 after 20 degC missed by 8 %")
    yield PhysicsTest(
        id="limits.flux_map", point=10, proves="Between its solved points the flux map gives the torque of direct solves, also at the high speeds that decide the magnet",
        problem={"kind": "flux_map_errors", "motor": thesis.MAIN, "current_A": 555.0, "remanence_T": 1.5, "recoil_permeability": 1.2,
                 "points": [[1.0, 45], [1.0, 71], [1.0, 79], [1.0, 84], [0.9, 78]]}, exact={"worst_torque_error_share": 0.0},
        tolerance={"worst_torque_error_share": absolute(0.01)}, mistakes={"too few angles and rotor positions": {"worst_torque_error_share": 0.022}},
        source="my pick: 1 %, a fifth of the limit against the thesis")
    exact = {"peak_short_circuit_20_C_A": 1710.0, "peak_short_circuit_120_C_A": 1640.0}
    yield PhysicsTest(
        id="benchmark.short_circuit", point=10, proves="The benchmark's worst short-circuit current is reproduced, cold and hot",
        problem={"kind": "motor_short_circuit", "motor": thesis.BENCHMARK, "temperatures_C": [20, 120]}, exact=exact,
        tolerance={name: rel(0.10) for name in exact}, mistakes={"steady value used as peak": scaled(exact, 0.6)}, source="Fig. 4.8, read from the plot")
    yield PhysicsTest(
        id="benchmark.no_damage", point=10, proves="The benchmark's magnets are undamaged at full load, as the thesis states",
        problem={"kind": "motor_demagnetization", "motor": thesis.BENCHMARK, "current_A": 717}, exact={"damaged_area_mm2": 0.0},
        tolerance={"damaged_area_mm2": absolute(0.1)}, mistakes={"coercivity in the wrong units": {"damaged_area_mm2": 240.0}}, source="Table 7.1")
    yield PhysicsTest(
        id="calibration.fast_model", point=10, proves="After calibration the fast model follows the field solver at points it was not tuned on",
        problem={"kind": "calibrated_model_errors", "motor": thesis.BENCHMARK}, exact={"worst_torque_error_share": 0.0, "worst_flux_error_share": 0.0},
        tolerance={"worst_torque_error_share": absolute(0.02), "worst_flux_error_share": absolute(0.02)},
        mistakes={"judged on its own tuning points and off elsewhere": {"worst_torque_error_share": 0.08}, "cross-saturation ignored": {"worst_flux_error_share": 0.05}},
        source="my pick: 2 %, below the 5 % limit against the thesis")
    lengths = {"L75": {"length_mm": 75, "current_A": 717, "copper_kg": 3.45}, "L95": {"length_mm": 95, "current_A": 572, "copper_kg": 3.82}}
    exact = {f"torque_{name}_{speed}_rpm_Nm": torque for name, points in thesis.TORQUE_LIMITS.items() for speed, torque in points.items()}
    yield PhysicsTest(
        id="benchmark.torque_curve", point=10, proves="Both NdFeB motors follow the thesis's torque limit up to 15,000 rpm, not only at one point",
        problem={"kind": "motor_torque_limits", "motor": thesis.BENCHMARK, "temperature_C": 120, "supply_V": 400,
                 "motors": {name: {**lengths[name], "speeds_rpm": list(points)} for name, points in thesis.TORQUE_LIMITS.items()}},
        exact=exact, tolerance={name: rel(0.05) for name in exact},
        mistakes={"magnets at 20 degC": scaled(exact, 1.13), "line voltage used as phase voltage": scaled(exact, 1.7)},
        source="Corners of the stairs in Fig. 4.6. Copper mass from Table 7.3 (L75) and Table 4.7 (L95). Magnets at 120 degC as accepted")
    exact = {"remanence_T": 1.153}
    yield PhysicsTest(
        id="calibration.finds_the_benchmark_magnet", point=10, proves="The method that infers the iron nitride magnet finds the NdFeB magnet, which the thesis prints, from its printed torque curve",
        problem={"kind": "benchmark_magnet", "motor": thesis.BENCHMARK, "recoil_permeability": 1.0519, "torque_limit": [list(corner) for corner in thesis.TORQUE_LIMITS["L75"].items()]}, exact=exact,
        tolerance={"remanence_T": rel(0.05)}, mistakes={"fitted to one torque value": {"remanence_T": 1.05}}, source="Fig. 3.6 at 120 degC, the accepted temperature")
    hidden = {"remanence_T": 1.42, "recoil_permeability": 1.08, "knee_kA_per_m": -180.0}
    yield PhysicsTest(
        id="calibration.finds_a_known_curve", point=10, proves="Fed with results made from a known curve, all torques printed 3 % low, the fit still gives that curve back within its range",
        problem={"kind": "infer_curve_from_made_up_results", "motor": thesis.MAIN, "hidden_curve": hidden, "printed_share": 0.97},
        exact={"true_curve_outside_range": 0, "remanence_T": hidden["remanence_T"]},
        tolerance={"true_curve_outside_range": absolute(0), "remanence_T": rel(0.05)},
        mistakes={"range too narrow": {"true_curve_outside_range": 1}, "the 3 % hidden in the magnet": {"remanence_T": 1.33}}, source="self-made problem with a known answer")
    exact = {f"torque_iron_nitride_{speed}_rpm_Nm": torque for speed, torque in thesis.MAIN_TORQUE_LIMIT.items()}
    yield PhysicsTest(
        id="calibration.torque_curve", point=10, proves="With the inferred remanence the iron nitride motor follows SyR-e's whole torque limit up to 15,000 rpm",
        problem={"kind": "motor_torque_limits", "motor": thesis.MAIN, "magnet": "inferred", "supply_V": 400,
                 "motors": {"iron_nitride": {"length_mm": 145, "current_A": 555, "copper_kg": 5.84, "speeds_rpm": list(thesis.MAIN_TORQUE_LIMIT)}}},
        exact=exact, tolerance={name: rel(0.05) for name in exact},
        mistakes={"remanence fitted to one torque": {f"torque_iron_nitride_{speed}_rpm_Nm": 1.15 * torque for speed, torque in thesis.MAIN_TORQUE_LIMIT.items() if speed > 9000},
                  "line voltage used as phase voltage": scaled(exact, 1.7)},
        source="Corners of the stairs in Fig. 5.22; copper mass from Table 7.3")
    torque, _, one, five = thesis.RESULTS[thesis.MAIN]
    # JMAG's peak voltage, 460 V, is reported and not judged: its time step is not printed. calibration.voltage_like_for_like judges SyR-e's 400 V.
    exact = {"torque_Nm": torque, "area_1_percent_mm2": one, "area_5_percent_mm2": five}
    yield PhysicsTest(
        id="calibration.fits_the_main_motor", point=10, proves="The inferred iron nitride curve reproduces the motor it was fitted to",
        problem={"kind": "motor_performance", "motor": thesis.MAIN, "current_A": 555, "speed_rpm": 5500, "magnet": "inferred"}, exact=exact,
        tolerance={"torque_Nm": rel(0.05), "area_1_percent_mm2": rel(0.30), "area_5_percent_mm2": rel(0.30)},
        mistakes={"NdFeB magnets left in": {"torque_Nm": 1.12 * torque}, "straight curve without a knee": {"area_1_percent_mm2": 0.0, "area_5_percent_mm2": 0.0}},
        source="Table 7.1")
    yield PhysicsTest(
        id="calibration.unseen_motors_not_read", point=10, proves="The fit never reads the results of the two motors kept for the final test",
        problem={"kind": "fit_reads"}, exact={"unseen_results_read": 0}, tolerance={"unseen_results_read": absolute(0)},
        mistakes={"peeked": {"unseen_results_read": 1}}, source="rule: the test motors stay unseen")
    slope, spread, reading = 2.0, 0.5, 0.1  # one unknown x with y = slope x + size, a size known to 0.5, one reading of 7.0 known to 0.1
    exact = {"middle": 7.0 / slope, "deviation": math.hypot(spread, reading) / slope}
    yield PhysicsTest(
        id="temperature.known_range", point=10, proves="The range estimate gives the exact middle and width when one unknown and one uncertain size share a reading",
        problem={"kind": "known_range", "slope": slope, "size_error": spread, "reading": 7.0, "reading_error": reading}, exact=exact,
        tolerance={name: rel(1e-4) for name in exact},
        mistakes={"uncertain size ignored": {"deviation": reading / slope}, "errors added, not squared": {"deviation": (spread + reading) / slope}},
        second_method={"deviation": float(np.std((7.0 - np.random.default_rng(1).normal(0, spread, 10**6) - np.random.default_rng(2).normal(0, reading, 10**6)) / slope))},
        second_tolerance=5e-3)
    yield PhysicsTest(
        id="temperature.finds_a_known_temperature", point=10,
        proves="Fed with results solved at a hidden temperature on a motor with hidden size errors, the range estimate still holds the hidden temperature",
        problem={"kind": "hidden_temperature", "motor": thesis.BENCHMARK, "temperature_C": 70, "size_errors": {"airgap": 1.0, "ribs": -0.8, "thickness": 0.7, "slot_width": 0.6}},
        exact={"outside_range": 0}, tolerance={"outside_range": absolute(0)}, mistakes={"sizes trusted as read": {"outside_range": 1}}, source="self-made problem with a known answer")
    yield PhysicsTest(
        id="temperature.solved_at_the_estimate", point=10,
        proves="A motor solved afresh at the best temperature, with the sizes that go with it, gives the torque that the range estimate predicted",
        problem={"kind": "solved_at_the_estimate", "motor": thesis.BENCHMARK}, exact={"worst_torque_error_share": 0.0},
        tolerance={"worst_torque_error_share": absolute(0.01)}, mistakes={"effects of the sizes do not add up": {"worst_torque_error_share": 0.03}},
        source="my pick: 1 %, a fifth of the limit against the thesis")
    yield PhysicsTest(
        id="temperature.reaches_the_iron_nitride_range", point=10,
        proves="The iron nitride range uses the method's error at the estimated NdFeB temperature, not at an assumed one",
        problem={"kind": "method_error_carried"}, exact={"difference_share": 0.0}, tolerance={"difference_share": absolute(1e-3)},
        mistakes={"4 % from 120 degC kept": {"difference_share": 0.04}}, source="data/magnet_temperature.json")
    yield PhysicsTest(
        id="calibration.sensitivities", point=10, proves="Torque sensitivity to magnet strength agrees with two nearby solves",
        problem={"kind": "motor_sensitivity", "motor": thesis.BENCHMARK}, exact={"difference_share": 0.0}, tolerance={"difference_share": absolute(1e-3)},
        mistakes={"magnet term left out of the derivative": {"difference_share": 0.3}}, source="definition of a derivative")
    exact = {"smooth_voltage_V": 400.0}
    yield PhysicsTest(
        id="calibration.voltage_like_for_like", point=10, proves="Without slot harmonics, as SyR-e counts it, the main motor reaches the supply voltage at SyR-e's base speed",
        problem={"kind": "motor_performance", "motor": thesis.MAIN, "current_A": 555, "speed_rpm": 5500, "magnet": "inferred"}, exact=exact,
        tolerance={"smooth_voltage_V": rel(0.05)}, mistakes={"one path instead of two": scaled(exact, 2), "phase voltage reported": scaled(exact, 3**-0.5)},
        source="400 V supply; 5500 rpm in Table 5.3, SyR-e result")
    low, high = thesis.MAIN_RIPPLE
    exact = {"L75": thesis.BENCHMARK_RIPPLE / 2, "p4-q2-mod": (low + high) / 2}
    yield PhysicsTest(
        id="benchmark.torque_ripple", point=10, proves="Torque ripple at full current, which was never fitted, lies in the band that the thesis draws for both motors",
        problem={"kind": "torque_ripple", "currents_A": {"L75": 717, "p4-q2-mod": 555}, "current_angle_deg": 45}, exact=exact,
        tolerance={"L75": absolute(thesis.BENCHMARK_RIPPLE / 2), "p4-q2-mod": absolute((high - low) / 2)},
        mistakes={"half of peak to peak": {"p4-q2-mod": 0.23}, "motors swapped": {"L75": 0.45, "p4-q2-mod": 0.18}}, source="Fig. 7.3")
