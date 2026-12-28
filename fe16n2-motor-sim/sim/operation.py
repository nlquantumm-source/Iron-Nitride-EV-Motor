"""How a motor performs: best current angle, voltage, worst short-circuit current and magnet damage."""
import math
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from sim import frames
from sim.motor import Motor

CYCLE = 90  # mesh steps in 60 electrical degrees, after which torque and voltage repeat
RPM = 2 * math.pi / 60
MAGNET_AREA, MAGNET_B = 3, 5  # columns of a solved magnet point
SEARCH = tuple(map(math.radians, (38, 45, 52)))


def average_flux(motor, d, q, positions=3):
    """d and q flux linkages averaged over one cycle. Three even positions cancel the 6th and 12th harmonics."""
    answers = motor.solve(*(motor.at(d, q, CYCLE // positions * k) for k in range(positions)))
    return np.mean([answer.flux() for answer in answers], axis=0).tolist()


def average_torque(motor, d, q):
    return frames.torque(*average_flux(motor, d, q), d, q, motor.geometry["pole_pairs"])


def best_angle(motor, current):
    """The current angle with the most torque: the top of a parabola through three angles, as data/system.json sets for every motor."""
    torques = [average_torque(motor, *frames.from_current_angle(current, angle)) for angle in SEARCH]
    top = np.polyfit(SEARCH, torques, 2)
    angle = -top[1] / (2 * top[0])
    if top[0] >= 0 or not SEARCH[0] <= angle <= SEARCH[-1]:
        raise RuntimeError("the best current angle lies outside the searched range")
    return angle


def motor_performance(problem, folder):
    """Winding resistance is left out: the thesis does not print it, and at base speed it changes the voltage by about 1 %."""
    motor = Motor(problem["motor"], folder, temperature=problem.get("temperature_C"))
    angle = best_angle(motor, problem["current_A"])
    d, q = frames.from_current_angle(problem["current_A"], angle)
    flux = average_flux(motor, d, q)
    pairs = motor.geometry["pole_pairs"]
    return {"torque_Nm": frames.torque(*flux, d, q, pairs), "current_angle_deg": math.degrees(angle),
            "voltage_V": frames.line_voltage(*flux, d, q, 0.0, problem["speed_rpm"] * RPM, pairs)}


def short_circuit_peak(motor, before):
    """The flux linkage cannot jump at the fault. Without losses it turns against the magnets half a cycle later at full size, and the
    current follows it there along the d axis (SyR-e's 'hyper-worst case')."""
    size = math.hypot(*average_flux(motor, *before))
    low, high = -2.0 * math.hypot(*before), -3.0 * math.hypot(*before)
    flux_low, flux_high = (average_flux(motor, d, 0.0)[0] for d in (low, high))
    for _ in range(12):
        d = low + (-size - flux_low) * (high - low) / (flux_high - flux_low)
        flux = average_flux(motor, d, 0.0)[0]
        if abs(flux + size) < 1e-3 * size:
            return -d
        low, flux_low, high, flux_high = high, flux_high, d, flux
    raise RuntimeError("the short-circuit current did not settle")


def motor_short_circuit(problem, folder):
    """The motors are meshed one after another, because Gmsh runs only once at a time, and then solved side by side."""
    motors = []
    for temperature in problem["temperatures_C"]:
        place = folder / str(temperature)
        place.mkdir()
        motors.append(Motor(problem["motor"], place, temperature=temperature))

    def peak(motor):
        current = motor.motor["operation"]["peak_current"]
        return short_circuit_peak(motor, frames.from_current_angle(current, best_angle(motor, current)))

    with ThreadPoolExecutor() as pool:
        return {f"peak_short_circuit_{motor.temperature}_C_A": value for motor, value in zip(motors, pool.map(peak, motors))}


def motor_demagnetization(problem, folder):
    """Magnet area whose flux density along its magnetization falls below zero. The thesis draws N42UH straight down to there for every
    temperature up to 120 degC (Fig. 3.6), so area above that line is certainly undamaged."""
    motor = Motor(problem["motor"], folder, temperature=problem.get("temperature_C"))
    d, q = frames.from_current_angle(problem["current_A"], best_angle(motor, problem["current_A"]))
    answers = motor.solve(*(motor.at(d, q, CYCLE // 6 * k) for k in range(6)))
    rows = np.array([answer.step.magnets for answer in answers])
    worst = rows[:, :, MAGNET_B].min(axis=0)
    return {"damaged_area_mm2": float(rows[0, worst < 0, MAGNET_AREA].sum() * 1e6)}
