"""The most torque a motor gives at each speed, within its current and its supply voltage, as SyR-e's torque-limit map counts it."""
import json
import math
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from scipy.interpolate import RectBivariateSpline

from sim import field, frames, inputs
from sim.motor import Motor
from sim.operation import RPM, average_flux

SUPPLY = 400.0  # V, the thesis's dc supply
COPPER_DENSITY, COPPER_RESISTIVITY = 8960.0, 1.724e-8  # kg/m3 and ohm m at 20 degC, handbook values
CURRENTS = (0.6, 0.8, 1.0)  # shares of the full current
ANGLES = tuple(map(math.radians, (38, 52, 60, 68, 75, 82, 90)))
POSITIONS = 5  # rotor positions per average. Three made the torque near 15,000 rpm 1.4 % too low, five are within 0.25 %


def winding_resistance(geometry, copper_mass):
    """From the mass of all copper, end windings included. Without skin effect or heating, which would raise it."""
    path = copper_mass / COPPER_DENSITY / geometry["conductor_area"] / (3 * geometry["parallel_paths"])
    return COPPER_RESISTIVITY * path / geometry["conductor_area"] / geometry["parallel_paths"]


def flux_table(motor, full_current):
    """d and q flux linkages from the field solver: rows are current shares from zero to one, columns are current angles."""
    points = [(share * full_current, angle) for share in CURRENTS for angle in ANGLES]
    with ThreadPoolExecutor(4) as pool:
        fluxes = list(pool.map(lambda point: average_flux(motor, *frames.from_current_angle(*point), POSITIONS), points))
    no_load = average_flux(motor, 0.0, 0.0, POSITIONS)[0]
    return np.concatenate([np.full((1, len(ANGLES), 2), (no_load, 0.0)), np.array(fluxes).reshape(len(CURRENTS), len(ANGLES), 2)])


def smooth(table, full_current):
    currents = [0.0, *(share * full_current for share in CURRENTS)]
    return [RectBivariateSpline(currents, ANGLES, table[:, :, axis]) for axis in (0, 1)]


def torque_limits(fluxes, pairs, current, resistance, supply, speeds):
    """Of all currents up to the largest one, those that the supply can push at each speed, and the most torque among them."""
    size, angle = np.linspace(0.05 * current, current, 80), np.linspace(ANGLES[0], ANGLES[-1], 400)
    flux_d, flux_q = (part(size, angle) for part in fluxes)
    d, q = -size[:, None] * np.sin(angle), size[:, None] * np.cos(angle)
    torque = frames.torque(flux_d, flux_q, d, q, pairs)
    limits = []
    for speed in speeds:
        omega = pairs * speed * RPM
        voltage = math.sqrt(3) * np.hypot(resistance * d - omega * flux_q, resistance * q + omega * flux_d)
        spare = supply - voltage
        allowed = spare >= 0
        # The best point lies where the voltage runs out, between two angles. Taking the nearest allowed angle gave up to 1 % too little.
        crossed = allowed[:, 1:] != allowed[:, :-1]
        share = spare[:, :-1][crossed] / (spare[:, :-1] - spare[:, 1:])[crossed]
        edge = torque[:, :-1][crossed] + share * np.diff(torque)[crossed]
        limits.append(max(float(torque[allowed].max(initial=0.0)), float(edge.max(initial=0.0))))
    return limits


def flux_map_errors(problem, folder):
    """The interpolated flux map against direct solves between its points, with twice as many rotor positions."""
    motor = Motor(problem["motor"], folder, magnet=field.linear_magnet(problem["remanence_T"], problem["recoil_permeability"]))
    pairs, worst = motor.geometry["pole_pairs"], 0.0
    fluxes = smooth(flux_table(motor, problem["current_A"]), problem["current_A"])
    for share, degrees in problem["points"]:
        size, angle = share * problem["current_A"], math.radians(degrees)
        d, q = frames.from_current_angle(size, angle)
        direct = frames.torque(*average_flux(motor, d, q, 2 * POSITIONS), d, q, pairs)
        worst = max(worst, abs(frames.torque(*(float(part(size, angle)[0, 0]) for part in fluxes), d, q, pairs) / direct - 1))
    return {"worst_torque_error_share": worst}


def known_motor_torque_limits(problem):
    """A round motor with constant inductance and no resistance, whose limit is known exactly."""
    inductance = problem["inductance_H"]
    fluxes = (lambda size, angle: problem["flux_Wb"] - inductance * size[:, None] * np.sin(angle), lambda size, angle: inductance * size[:, None] * np.cos(angle))
    limits = torque_limits(fluxes, problem["pole_pairs"], problem["current_A"], 0.0, problem["supply_V"], problem["speeds_rpm"])
    return {f"torque_{speed}_rpm_Nm": limit for speed, limit in zip(problem["speeds_rpm"], limits)}


def motor_torque_limits(problem, folder):
    """Motors that differ only in length and current share one flux map: flux linkage is proportional to the length."""
    if problem.get("magnet") == "inferred":
        curve = json.loads((inputs.SYSTEM_FILE.parent / "inferred_magnet.json").read_text())["curve"]
        motor = Motor(problem["motor"], folder, magnet=field.linear_magnet(curve["remanence"], curve["permeability"]))
    else:
        motor = Motor(problem["motor"], folder, temperature=problem["temperature_C"])
    full = max(case["current_A"] for case in problem["motors"].values())
    fluxes = smooth(flux_table(motor, full), full)
    answers = {}
    for name, case in problem["motors"].items():
        stretch = case["length_mm"] * 1e-3 / motor.geometry["stack_length"]
        longer = [lambda size, angle, part=part, stretch=stretch: stretch * part(size, angle) for part in fluxes]
        limits = torque_limits(longer, motor.geometry["pole_pairs"], case["current_A"], winding_resistance(motor.geometry, case["copper_kg"]),
                               problem["supply_V"], case["speeds_rpm"])
        answers |= {f"torque_{name}_{speed}_rpm_Nm": limit for speed, limit in zip(case["speeds_rpm"], limits)}
    return answers


CAP = 555.0  # A, most current straight against the magnets. There 0.86 % of the magnet area loses more than 1 %, within SyR-e's 1 % rule (p. 36)
MARGIN = 0.995  # the search leaves half a per cent of the voltage, because its flux map is that exact


def best_points(fluxes, pairs, current, resistance, supply, speeds, cap):
    """The currents with the most torque at each speed: speed, d and q current, torque."""
    size, angle = np.linspace(0.05 * current, current, 160), np.linspace(ANGLES[0], ANGLES[-1], 800)
    flux_d, flux_q = (part(size, angle) for part in fluxes)
    d, q = -size[:, None] * np.sin(angle), size[:, None] * np.cos(angle)
    torque = frames.torque(flux_d, flux_q, d, q, pairs)
    found = []
    for speed in speeds:
        omega = pairs * speed
        voltage = math.sqrt(3) * np.hypot(resistance * d - omega * flux_q, resistance * q + omega * flux_d)
        allowed = np.where((voltage <= supply * MARGIN) & (-d <= cap), torque, -np.inf)
        k = np.unravel_index(allowed.argmax(), allowed.shape)
        found.append((speed, float(d[k]), float(q[k]), float(torque[k])))
    return found


def operating_points(problem, folder):
    """Finds the best currents up to the highest speed, then solves those points afresh and counts the ones beyond a limit."""
    from sim import calibration
    motor, curve = inputs.load_system()["motors"][problem["motor"]], calibration.inferred_curve()
    model = calibration.TorqueLimits(folder, motor)
    pairs, current, resistance, supply = model.rest
    speeds = np.linspace(1000, problem["highest_speed_rpm"], 8) * RPM
    points = best_points(smooth(model.table(curve.remanence, curve.permeability), current), pairs, current, resistance, supply, speeds, CAP)
    solver = Motor(problem["motor"], folder, magnet=field.linear_magnet(curve.remanence, curve.permeability))
    with ThreadPoolExecutor(4) as pool:
        fluxes = list(pool.map(lambda point: average_flux(solver, point[1], point[2], POSITIONS), points))
    voltages = [frames.line_voltage(*flux, d, q, resistance, speed, pairs) for flux, (speed, d, q, _) in zip(fluxes, points)]
    return {"points_above_400_V": sum(voltage > supply for voltage in voltages), "points_above_555_A": sum(math.hypot(d, q) > current * (1 + 1e-9) for _, d, q, _ in points),
            "points_above_cap": sum(-d > CAP * (1 + 1e-9) for _, d, _, _ in points),
            "points": [{"rpm": speed / RPM, "d": d, "q": q, "torque": torque, "voltage": voltage} for (speed, d, q, torque), voltage in zip(points, voltages)]}
