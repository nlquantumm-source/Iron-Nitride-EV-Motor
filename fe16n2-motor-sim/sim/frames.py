"""Phase quantities, rotor-frame (d, q) quantities and the winding that links them. Peak values throughout.

The d axis points along the magnets, the q axis 90 electrical degrees ahead in the direction of rotation."""
import math

THIRD = 2 * math.pi / 3
# Phase and direction of the current in the six slots of a pole, from the low side to the high side.
# Positive phase A current alone pushes flux out of the pole along its centre line, where the d axis is at rotor angle zero.
WINDING = (("a", -1), ("c", 1), ("c", 1), ("b", -1), ("b", -1), ("a", 1))


def to_phases(d, q, angle=0.0):
    return {phase: d * math.cos(angle - k * THIRD) - q * math.sin(angle - k * THIRD) for k, phase in enumerate("abc")}


def to_rotor(phases, angle=0.0):
    d = 2 / 3 * sum(phases[phase] * math.cos(angle - k * THIRD) for k, phase in enumerate("abc"))
    q = -2 / 3 * sum(phases[phase] * math.sin(angle - k * THIRD) for k, phase in enumerate("abc"))
    return d, q


def from_current_angle(current, gamma):
    """The thesis counts the current angle from the q axis towards the negative d axis (Eq. 7)."""
    return -current * math.sin(gamma), current * math.cos(gamma)


def torque(flux_d, flux_q, d, q, pole_pairs):
    return 1.5 * pole_pairs * (flux_d * q - flux_q * d)


def line_voltage(flux_d, flux_q, d, q, resistance, speed, pole_pairs):
    """Peak voltage between two phases at a steady speed in rad/s (Eq. 5)."""
    omega = pole_pairs * speed
    return math.sqrt(3) * math.hypot(resistance * d - omega * flux_q, resistance * q + omega * flux_d)


def slot_currents(geometry, d, q, angle=0.0):
    phases = to_phases(d, q, angle)
    per_slot = geometry["conductors_per_slot"] / geometry["parallel_paths"]
    return [sign * phases[phase] * per_slot for phase, sign in WINDING]


def dq_transform(problem):
    angle = math.radians(problem["electrical_angle_deg"])
    phases = to_phases(problem["d_A"], problem["q_A"], angle)
    d, q = to_rotor(phases, angle)
    return {**{f"i_{phase}_A": value for phase, value in phases.items()}, "d_back_A": d, "q_back_A": q}


def dq_torque(problem):
    d, q = problem["d_A"], problem["q_A"]
    return {"torque_Nm": torque(problem["flux_Wb"] + problem["Ld_H"] * d, problem["Lq_H"] * q, d, q, problem["pole_pairs"])}


def current_angle(problem):
    d, q = from_current_angle(problem["current_A"], math.radians(problem["angle_deg"]))
    return {"d_A": d, "q_A": q}


def dq_voltage(problem):
    return {"line_voltage_V": line_voltage(problem["flux_d_Wb"], problem["flux_q_Wb"], problem["d_A"], problem["q_A"], problem["resistance_ohm"],
                                           problem["speed_rpm"] * 2 * math.pi / 60, problem["pole_pairs"])}
