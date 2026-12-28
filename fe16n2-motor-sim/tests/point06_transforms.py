"""Points 5 and 6, coordinate transforms and non-dimensional form: rotation, rotor-frame axes, torque, voltage and scaling."""
import math

from scipy.integrate import quad

from tests import materials as mat
from tests import thesis
from tests.radial import MU0, RadialField
from tests.spec import PhysicsTest, absolute, rel, scaled
from tests.thesis import BENCHMARK

ROTOR, BORE, PAIRS = 0.0931, 0.0938, 4


def sheet_torque(rotor_sheet, stator_sheet, angle, pairs=PAIRS):
    """Torque per metre on the rotor: two sine-wave current sheets on ideal iron, electrical angle apart."""
    ratio = (BORE / ROTOR)**pairs
    return 2 * math.pi * MU0 * rotor_sheet * stator_sheet * ROTOR * BORE * math.sin(angle) / (ratio - 1 / ratio)


def sheet_torque_by_stress(rotor_sheet, stator_sheet, angle):
    """Maxwell stress on a circle inside the gap, from the finite-volume field."""
    gap = [(ROTOR, BORE, lambda r: 1 / MU0)]
    fields = []
    for radius, density in ((ROTOR, rotor_sheet), (BORE, stator_sheet)):
        field = RadialField(gap, PAIRS)
        field.add_sheet(radius, density)
        fields.append(field.solve())
    r = (ROTOR + BORE) / 2
    from_rotor, from_stator = fields

    def stress(theta):
        wave, shifted = PAIRS * theta, PAIRS * theta - angle
        radial = -PAIRS / r * (from_rotor.potential(r) * math.sin(wave) + from_stator.potential(r) * math.sin(shifted))
        around = -(from_rotor.slope(r) * math.cos(wave) + from_stator.slope(r) * math.cos(shifted))
        return radial * around / MU0

    return r**2 * quad(stress, 0, 2 * math.pi, epsrel=1e-9, limit=200)[0]


def torque_tests():
    for degrees in (30, 90, 200):
        angle = math.radians(degrees)
        exact = {"torque_Nm_per_m": sheet_torque(5e4, 8e4, angle)}
        yield PhysicsTest(
            id=f"torque.current_sheets_{degrees}_degrees", point=6, proves=f"Torque has the exact size and direction at {degrees} electrical degrees",
            problem={"kind": "current_sheets", "rotor_A_per_m": 5e4, "stator_A_per_m": 8e4, "electrical_angle_deg": degrees,
                     "pole_pairs": PAIRS, "radii_m": [ROTOR, BORE]},
            exact=exact, tolerance={"torque_Nm_per_m": rel(5e-3)},
            mistakes={"sign wrong": scaled(exact, -1), "one pole reported as the whole motor": scaled(exact, 1 / 8),
                      "mechanical and electrical angle mixed":
                      {"torque_Nm_per_m": sheet_torque(5e4, 8e4, angle * PAIRS)},
                      "2 % high": scaled(exact, 1.02)},
            second_method={"torque_Nm_per_m": sheet_torque_by_stress(5e4, 8e4, angle)},
            second_tolerance=2e-3)
    for name, proves, problem, limit, mistake in (
            ("two_methods_agree", "Stress torque and energy torque agree on the benchmark motor", "motor_torque_two_ways", 1e-2, 0.03),
            ("same_at_any_radius", "Torque does not depend on where in the airgap it is measured", "motor_torque_radii", 1e-2, 0.05),
            ("action_equals_reaction", "Stator torque is equal and opposite to rotor torque", "motor_torque_reaction", 1e-6, 1e-3),
            ("one_pole_equals_two", "One pole with sign-flipping sides gives the same answer as two poles", "motor_one_or_two_poles", 1e-6, 1e-3),
            ("repeats_every_pole", "Turning one full pole flips the field and leaves torque unchanged", "motor_turn_one_pole", 1e-6, 1e-3),
            ("rotation_adds_no_error", "A smooth magnet rotor feels no torque at any angle", "motor_smooth_rotor", 1e-6, 1e-3)):
        yield PhysicsTest(
            id=f"torque.{name}", point=6, proves=proves, problem={"kind": problem, "motor": BENCHMARK}, exact={"difference_share": 0.0},
            tolerance={"difference_share": absolute(limit)}, mistakes={"visible error": {"difference_share": mistake}},
            source="physical law; the limit is my pick")


def phases(d, q, angle):
    return [d * math.cos(angle - k * 2 * math.pi / 3) - q * math.sin(angle - k * 2 * math.pi / 3) for k in range(3)]


def dq_tests():
    d, q, angle = -120.0, 350.0, math.radians(25)
    a, b, c = phases(d, q, angle)
    exact = {"i_a_A": a, "i_b_A": b, "i_c_A": c, "d_back_A": d, "q_back_A": q}
    alpha, beta = (2 * a - b - c) / 3, (b - c) / math.sqrt(3)
    swapped = phases(q, d, angle)
    yield PhysicsTest(
        id="winding.dq_round_trip", point=6, proves="Phase currents and rotor-frame currents convert both ways without loss",
        problem={"kind": "dq_transform", "d_A": d, "q_A": q, "electrical_angle_deg": 25},
        exact=exact, tolerance={name: absolute(1e-9) for name in exact},
        mistakes={"d and q swapped": dict(zip(("i_a_A", "i_b_A", "i_c_A"), swapped)),
                  "power-invariant scaling mixed in": scaled(exact, math.sqrt(2 / 3), "d_back_A", "q_back_A")},
        second_method={"d_back_A": alpha * math.cos(angle) + beta * math.sin(angle),
                       "q_back_A": -alpha * math.sin(angle) + beta * math.cos(angle)})
    flux, ld, lq = 0.07, 0.2e-3, 0.6e-3
    torque = 1.5 * PAIRS * (flux * q + (ld - lq) * d * q)
    power_wave = sum(e * i for e, i in zip(phases(-lq * q, flux + ld * d, angle), (a, b, c)))
    yield PhysicsTest(
        id="winding.torque_formula", point=6, proves="Rotor-frame torque keeps the 3/2 factor and the reluctance term",
        problem={"kind": "dq_torque", "flux_Wb": flux, "Ld_H": ld, "Lq_H": lq, "d_A": d, "q_A": q, "pole_pairs": PAIRS},
        exact={"torque_Nm": torque}, tolerance={"torque_Nm": rel(1e-12)},
        mistakes={"3/2 left out": {"torque_Nm": torque / 1.5}, "reluctance torque left out": {"torque_Nm": 1.5 * PAIRS * flux * q},
                  "poles used as pole pairs": {"torque_Nm": 2 * torque}},
        second_method={"torque_Nm": PAIRS * power_wave})
    yield PhysicsTest(
        id="winding.currents_cancel", point=6, proves="Phase currents always sum to zero, and slot currents match the winding",
        problem={"kind": "motor_winding", "motor": BENCHMARK}, exact={"phase_sum_A": 0.0, "slots_with_wrong_phase": 0, "winding_factor": thesis.winding_factor()},
        tolerance={"phase_sum_A": absolute(1e-9), "slots_with_wrong_phase": absolute(0), "winding_factor": rel(1e-6)},
        mistakes={"two slots swapped": {"slots_with_wrong_phase": 2}, "one phase reversed": {"phase_sum_A": 717.0},
                  "coils one slot short": {"winding_factor": thesis.winding_factor() * math.sin(math.radians(75))}},
        second_method={"winding_factor": abs(sum(math.e**(1j * math.radians(30 * k)) for k in range(2))) / 2},
        source="48 slots, 8 poles, two slots per pole per phase (Table 4.8); full pitch is assumed, as approved")


def winding_tests():
    slot_current = 6 * 717 / 2
    yield PhysicsTest(
        id="winding.slot_current", point=6, proves="The current in a slot counts every pin and both parallel paths",
        problem={"kind": "motor_winding", "motor": BENCHMARK, "peak_current_A": 717}, exact={"peak_slot_current_A": slot_current},
        tolerance={"peak_slot_current_A": rel(1e-9)}, mistakes={"parallel paths ignored": {"peak_slot_current_A": 2 * slot_current},
                                                                 "RMS current used": {"peak_slot_current_A": slot_current / math.sqrt(2)}},
        second_method={"peak_slot_current_A": 2 * 24 * 717 / 16}, source="Table 4.8, 24 turns in series over 16 slots per phase")
    current, gamma = 717.0, math.radians(50)
    exact = {"d_A": -current * math.sin(gamma), "q_A": current * math.cos(gamma)}
    yield PhysicsTest(
        id="winding.current_angle", point=6, proves="The thesis's current angle is counted from the q axis, against the magnets",
        problem={"kind": "current_angle", "current_A": current, "angle_deg": 50}, exact=exact, tolerance={name: rel(1e-12) for name in exact},
        mistakes={"counted from the d axis": {"d_A": -current * math.cos(gamma), "q_A": current * math.sin(gamma)},
                  "helping the magnets": {"d_A": current * math.sin(gamma)}}, source="Eqs. (7) and (8)")
    d, q, resistance, speed = -300.0, 400.0, 0.01, 5500.0
    flux_d, flux_q = 0.05, 0.12
    omega = PAIRS * speed * 2 * math.pi / 60
    v_d, v_q = resistance * d - omega * flux_q, resistance * q + omega * flux_d
    waves = [phases(v_d, v_q, 2 * math.pi * k / 36000) for k in range(36000)]
    exact = {"line_voltage_V": math.sqrt(3) * math.hypot(v_d, v_q)}
    yield PhysicsTest(
        id="winding.voltage", point=6, proves="Voltage is the peak between two phases, the value the 400 V supply limits",
        problem={"kind": "dq_voltage", "d_A": d, "q_A": q, "flux_d_Wb": flux_d, "flux_q_Wb": flux_q, "resistance_ohm": resistance,
                 "speed_rpm": speed, "pole_pairs": PAIRS},
        exact=exact, tolerance={"line_voltage_V": rel(1e-9)},
        mistakes={"phase voltage reported": scaled(exact, 1 / math.sqrt(3)), "RMS reported": scaled(exact, 1 / math.sqrt(2)),
                  "mechanical speed used": scaled(exact, 1 / PAIRS)},
        second_method={"line_voltage_V": max(a - b for a, b, _ in waves)}, second_tolerance=1e-6, source="Eq. (5)")


def scaling_tests():
    """Magnetostatics has no length of its own: sizes x s with currents x s leaves every flux density unchanged."""
    for name, scale in (("double", 2.0), ("half", 0.5)):
        exact = {"torque_per_length_ratio": scale**2, "airgap_B_ratio": 1.0, "flux_linkage_per_length_ratio": scale, "magnet_H_ratio": 1.0}
        small, large = (2 * math.pi * MU0 * 5e4 * 8e4 * r * b / ((b / r)**PAIRS - (r / b)**PAIRS)
                        for r, b in ((ROTOR, BORE), (scale * ROTOR, scale * BORE)))
        yield PhysicsTest(
            id=f"scaling.{name}_size", point=6, proves=f"A motor of {name} size with currents scaled alike has the same field everywhere, saturated steel included",
            problem={"kind": "motor_scaled", "motor": BENCHMARK, "length_scale": scale, "current_scale": scale}, exact=exact,
            tolerance={key: rel(1e-6) for key in exact},
            mistakes={"torque scaled with length only": {"torque_per_length_ratio": scale}, "current not scaled": {"airgap_B_ratio": 0.98},
                      "a size typed into the code": {"magnet_H_ratio": 1.01}, "linkage scaled with area": {"flux_linkage_per_length_ratio": scale**2}},
            second_method={"torque_per_length_ratio": large / small}, source="similarity law of static fields")
    yield PhysicsTest(
        id="scaling.turns", point=6, proves="Twice the turns with half the current gives the same torque and twice the flux linkage",
        problem={"kind": "motor_rewound", "motor": BENCHMARK, "turns_scale": 2, "current_scale": 0.5},
        exact={"torque_ratio": 1.0, "flux_linkage_ratio": 2.0}, tolerance={"torque_ratio": rel(1e-9), "flux_linkage_ratio": rel(1e-9)},
        mistakes={"turns ignored in linkage": {"flux_linkage_ratio": 1.0}, "turns ignored in current": {"torque_ratio": 0.6}},
        source="only ampere-turns enter the field")
    yield PhysicsTest(
        id="scaling.length", point=6, proves="Doubling the stack length doubles torque in the 2D model",
        problem={"kind": "motor_length_ratio", "motor": BENCHMARK, "length_scale": 2}, exact={"torque_ratio": 2.0},
        tolerance={"torque_ratio": rel(1e-9)}, mistakes={"length ignored": {"torque_ratio": 1.0}}, source="2D model definition")
    yield PhysicsTest(
        id="scaling.per_unit_round_trip", point=6, proves="Dimensionless and SI forms convert both ways without loss",
        problem={"kind": "per_unit_round_trip", "motor": thesis.MAIN}, exact={"largest_difference_share": 0.0, "groups_with_a_unit": 0},
        tolerance={"largest_difference_share": absolute(1e-12), "groups_with_a_unit": absolute(0)},
        mistakes={"mu0 left out": {"largest_difference_share": 1.0}, "a group still has a unit": {"groups_with_a_unit": 1}}, source="definition")


def inductance_tests():
    exact = {"L_H_per_m": MU0 / (2 * math.pi) * (math.log(0.05 / 0.005) + 0.25)}
    yield PhysicsTest(
        id="inductance.round_wire", point=6, proves="Inductance includes the field inside the conductor",
        problem={"kind": "round_wire", "current_A": 100, "wire_radius_m": 0.005, "outer_radius_m": 0.05, "report": "inductance"},
        exact=exact, tolerance={"L_H_per_m": rel(1e-3)},
        mistakes={"inside of the wire ignored": {"L_H_per_m": MU0 / (2 * math.pi) * math.log(10)}, "energy factor missed": scaled(exact, 0.5)},
        second_method={"L_H_per_m": 2 * quad(lambda r: math.pi * r / MU0 * (MU0 / (2 * math.pi) * (r / 0.005**2 if r < 0.005 else 1 / r))**2,
                                             0, 0.05, points=[0.005])[0]})
    current = 2000.0
    apparent = quad(lambda r: mat.steel_b(current / (2 * math.pi * r)), 0.02, 0.03)[0] / current
    incremental = quad(lambda r: mat.steel_db_dh(current / (2 * math.pi * r)) / (2 * math.pi * r), 0.02, 0.03)[0]

    def linkage(amps):
        return quad(lambda r: mat.steel_b(amps / (2 * math.pi * r)), 0.02, 0.03, epsabs=0, epsrel=1e-12)[0]

    yield PhysicsTest(
        id="inductance.saturated_ring", point=6, proves="Apparent and incremental inductance differ correctly in saturated steel",
        problem={"kind": "ring_around_wire", "current_A": current, "material": mat.STEEL, "report": "inductance"},
        exact={"apparent_H_per_m": apparent, "incremental_H_per_m": incremental},
        tolerance={"apparent_H_per_m": rel(2e-3), "incremental_H_per_m": rel(5e-3)},
        mistakes={"one used for the other": {"incremental_H_per_m": apparent},
                  "unsaturated value used": {"incremental_H_per_m": MU0 * 4000 / (2 * math.pi) * math.log(1.5)}},
        second_method={"incremental_H_per_m": (linkage(current * 1.001) - linkage(current * 0.999)) / (0.002 * current)})
    for name, proves in (("symmetric", "Phase A acts on B exactly as B acts on A, even in saturated steel"),
                         ("derivative_matches_difference", "Automatic differentiation agrees with two nearby solves"),
                         ("energy_matches_linkage", "Magnet-free energy equals half of current times flux linkage in linear steel")):
        yield PhysicsTest(
            id=f"inductance.{name}", point=6, proves=proves, problem={"kind": f"motor_inductance_{name}", "motor": BENCHMARK},
            exact={"difference_share": 0.0}, tolerance={"difference_share": absolute(1e-4)},
            mistakes={"visible error": {"difference_share": 1e-2}}, source="physical law; the limit is my pick")


def tests():
    yield from torque_tests()
    yield from dq_tests()
    yield from winding_tests()
    yield from scaling_tests()
    yield from inductance_tests()
