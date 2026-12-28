"""How warm the magnets were in the thesis's NdFeB benchmark results. The thesis does not say, so this gives a best value with a range.

Two kinds of results are used together:

- the torque limits of L75 and L95 up to 15,000 rpm (Fig. 4.6, 31 points), whose magnet temperature is unknown and the same for both;
- the short-circuit currents of L75 at 20 and 120 degC (Fig. 4.8), whose temperatures are printed. They limit how far wrong the sizes can be.

Everything read from the thesis may be off by its reading error, and all of those errors are fitted along with the magnet strength. A size may
only move as far as its reading error makes likely. No allowance is made for what is unknown (steel grade, friction, the other solver's own error):
if the results miss by more than the reading errors explain, the range is widened by that measured excess. Fig. 3.6 turns the strength into a
temperature."""
import hashlib
import json
import math
import tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from sim import calibration, field, frames, inputs, limits, operation
from sim.motor import Motor

BENCHMARK, MIDDLE = "L75", 120
ENDS = (1.05, 1.31)  # T, flux maps for the effect of the magnet strength
RESPONSES = Path(__file__).resolve().parent.parent / "data/benchmark_responses.json"
EVIDENCE = RESPONSES.with_name("magnet_temperature_evidence.json")
RESULT = RESPONSES.with_name("magnet_temperature.json")
READ, TURN = 2e-4, math.radians(1)  # error of every size and angle read from Fig. 4.2
SIZES = ("airgap", "slot_width", "slot_opening", "slot_depth", "back_iron", "ribs", "bridges", "thickness", "magnet_length", "corners", "half_angle")
STEPS = {"half_angle": 0.5}  # sizes moved by less than their whole error, because the pocket could not be meshed at one degree
# Errors that need no field solve, one standard deviation each.
SPEED = 60.0  # rpm, all speeds read too high or too low together
COPPER = 1.068  # winding resistance over its value at 20 degC, from the printed copper loss of 5,677 W at 572 A (Table 4.3)
OTHERS = ("speed",)
POINT, STRENGTH_READ = 0.005, 0.005  # share of each torque point; T, Fig. 3.6
SPAN = 1.96  # standard deviations on either side that hold 95 %


def resized(errors):
    """The motor with its sizes moved by the given multiples of their reading errors."""
    def change(motor):
        g, layers = motor["geometry"], motor["magnets"].values()
        move = {name: errors.get(name, 0.0) * READ for name in SIZES}
        g["bore_radius"] += math.sqrt(2) * move["airgap"]  # bore and rotor were read apart
        g["slot_width"] += move["slot_width"]
        g["slot_opening"] += move["slot_opening"]
        g["slot_to_radius"] += move["slot_depth"]
        g["stator_outer_radius"] += move["back_iron"]
        for layer in layers:
            layer["rib_half"] += move["ribs"]
            reach = math.hypot(layer["bridge_x"], layer["bridge_y"])
            for axis in ("bridge_x", "bridge_y"):
                layer[axis] *= 1 - move["bridges"] / reach
            layer["thickness"] += move["thickness"]
            layer["magnet_length"] += move["magnet_length"]
            layer["corner_x"] += move["corners"]
            layer["half_angle"] += errors.get("half_angle", 0.0) * TURN
        return motor
    return change


def benchmark(folder, strength, errors=None):
    folder.mkdir()
    return Motor(BENCHMARK, folder, change=resized(errors or {}), magnet=field.linear_magnet(strength, permeability()))


def permeability():
    return inputs.load_system()["materials"]["N42UH"]["recoil_permeability"]


def fault_current(motor):
    current = motor.motor["operation"]["peak_current"]
    return operation.short_circuit_peak(motor, frames.from_current_angle(current, operation.best_angle(motor, current)))


def fault_of(folder, strength, errors):
    return fault_current(benchmark(folder, strength, errors))


def solved(folder, name, strength, errors, store):
    """Flux map and short-circuit current of one variant. Kept as soon as it is solved, so that a later failure costs nothing."""
    if not store.exists():
        motor = benchmark(folder / name, strength, errors)
        if name.startswith("remanence"):  # the same map as the calibration's own
            table = calibration.TorqueLimits(folder / name, motor.motor, BENCHMARK, ENDS, (permeability(),)).maps[ENDS.index(strength), 0]
        else:
            table = limits.flux_table(motor, motor.motor["operation"]["peak_current"])
        partial = store.with_suffix(".partial")
        partial.write_text(json.dumps({"map": np.asarray(table).tolist(), "fault": fault_current(motor)}))
        partial.replace(store)
    return json.loads(store.read_text())


def fingerprint():
    here = Path(__file__).parent
    system = inputs.load_system()
    inside = [system["motors"][BENCHMARK]["geometry"], system["motors"][BENCHMARK]["magnets"], system["materials"]["NO27"], system["materials"]["N42UH"],
              SIZES, STEPS, ENDS, READ, TURN, limits.CURRENTS, limits.ANGLES, limits.POSITIONS]
    return hashlib.sha256(json.dumps(inside).encode() + b"".join((here / f"{name}.py").read_bytes() for name in ("field", "mesh", "motor"))).hexdigest()[:16]


def responses(folder):
    """The benchmark as read, with a weaker and a stronger magnet, and with each size moved by its error."""
    middle = inputs.remanence(inputs.load_system(), BENCHMARK, MIDDLE)
    jobs = {"as_read": (middle, {}), **{f"remanence_{end}": (end, {}) for end in ENDS}, **{name: (middle, {name: STEPS.get(name, 1.0)}) for name in SIZES}}
    with ProcessPoolExecutor(4) as pool:
        waiting = {name: pool.submit(solved, folder, name, *job, field.SOLVER.parent / f"response-{fingerprint()}-{name}.json") for name, job in jobs.items()}
        rows = {name: future.result() for name, future in waiting.items()}
    return {"about": "Flux maps and short-circuit currents of the NdFeB benchmark for sim/temperature.py, written by that file.", "fingerprint": fingerprint(), "remanence": middle, "rows": rows}


class Benchmark:
    """The benchmark's results for any magnet strength and any set of errors: straight-line effects on the flux maps, then the exact torque limit."""

    def __init__(self, coil_pitch=6):
        # The thesis does not print the coil pitch. A shorter coil links its harmonic-free share of the flux and drives the airgap with the same share.
        self.share = math.sin(math.pi / 12 * coil_pitch)
        stored = json.loads(RESPONSES.read_text())
        if stored["fingerprint"] != fingerprint():
            raise RuntimeError("the stored responses belong to other inputs: run python -m sim.temperature")
        self.middle, rows = stored["remanence"], stored["rows"]
        maps = {name: np.array(row["map"]) for name, row in rows.items()}
        self.map, self.fault = maps["as_read"], rows["as_read"]["fault"]
        low, high = (f"remanence_{end}" for end in ENDS)
        # A parabola through the three magnet strengths.
        self.strengths = np.array([ENDS[0], self.middle, ENDS[1]])
        self.maps, self.faults = np.array([maps[low], self.map, maps[high]]), np.array([rows[low]["fault"], self.fault, rows[high]["fault"]])
        self.map_moves = np.array([(maps[name] - self.map) / STEPS.get(name, 1.0) for name in SIZES])
        self.fault_moves = np.array([math.log(rows[name]["fault"] / self.fault) / STEPS.get(name, 1.0) for name in SIZES])
        self.system = inputs.load_system()

    def weights(self, strength):
        nodes = self.strengths
        return np.array([math.prod((strength - other) / (node - other) for other in nodes if other != node) for node in nodes])

    def torques(self, strength, sizes, others, points):
        """points: length in m, peak current, copper mass and speeds of each motor."""
        speed, = others
        full = self.system["motors"][BENCHMARK]["operation"]["peak_current"]
        g = self.system["motors"][BENCHMARK]["geometry"]
        table = np.tensordot(self.weights(strength), self.maps, 1) + np.tensordot(sizes, self.map_moves[:len(sizes)], 1)
        fluxes, found = limits.smooth(table, full), []
        for length, current, mass, speeds in points:
            longer = [lambda size, angle, part=part, stretch=length / g["stack_length"]: stretch * self.share * part(self.share * size, angle) for part in fluxes]
            true = np.asarray(speeds) - SPEED * speed
            resistance = limits.winding_resistance(g, mass) * COPPER
            found.append(np.array(limits.torque_limits(longer, g["pole_pairs"], current, resistance, limits.SUPPLY, true)))
        return np.concatenate(found)

    def fault_currents(self, strengths, sizes):
        moved = math.exp(float(self.fault_moves[:len(sizes)] @ sizes))
        return np.array([float(self.weights(strength) @ self.faults) * moved / self.share for strength in strengths])


def spread_of(fit):
    """Standard deviations and correlations of everything fitted. The known errors are part of the residuals."""
    return np.linalg.inv(fit.jac.T @ fit.jac)


def temperature(strength):
    """Fig. 3.6 covers -40 to 180 degC. A strength beyond it gives the nearer end, which then only says 'at least' or 'at most'."""
    warm, strengths = np.array(inputs.load_system()["materials"]["N42UH"]["remanence_by_temperature"]).T
    return float(np.interp(-strength, -strengths, warm))


def printed(system):
    """Torque limits of both motors and the two short-circuit currents, as read from the thesis."""
    read = system["motors"][BENCHMARK]["published"]
    known = {name: motor for name, motor in inputs.read(json.loads(EVIDENCE.read_text()), "evidence", names_free=True).items() if name != "about"}
    points = [(motor["stack_length"], motor["peak_current"], motor["copper_mass"], [corner[0] / operation.RPM for corner in motor["torque_limit"]]) for motor in known.values()]
    torques = np.array([corner[1] for motor in known.values() for corner in motor["torque_limit"]])
    return points, torques, np.array([read[f"short_circuit_current_{warm}_C"] for warm in (20, 120)])


FAULT_READ = 30.0  # A, error of the two short-circuit currents in data/system.json


def estimate(model, points, torques, faults, keep=None, faults_used=True):
    """The best magnet strength with everything else, and its range. keep picks some of the torque points."""
    known = [inputs.remanence(model.system, BENCHMARK, warm) for warm in (20, 120)]
    keep = np.arange(len(torques)) if keep is None else np.asarray(keep)
    count = len(SIZES)

    def off(x):
        strength, sizes, others = x[0], x[1:1 + count], x[1 + count:]
        misses = [(model.torques(strength, sizes, others, points) / torques - 1)[keep] / POINT, x[1:]]
        if faults_used:
            misses.append((model.fault_currents(known, sizes) - faults) / FAULT_READ)
        return np.concatenate(misses)

    fit = least_squares(off, np.r_[1.12, np.zeros(count + len(OTHERS))], diff_step=1e-3, x_scale=np.r_[0.05, np.ones(count + len(OTHERS))])
    free = len(off(fit.x)) - len(fit.x)
    excess = max(1.0, math.sqrt(2 * fit.cost / free))  # how far the results miss beyond their reading errors
    deviation = math.hypot(excess * math.sqrt(spread_of(fit)[0, 0]), STRENGTH_READ)
    strength = float(fit.x[0])
    ends = [strength + side * SPAN * deviation for side in (1, -1)]
    return {"remanence": strength, "deviation": deviation, "remanence_range": ends[::-1], "temperature": temperature(strength),
            "temperature_range": [temperature(end) for end in ends], "errors": dict(zip((*SIZES, *OTHERS), fit.x[1:].tolist())), "excess": excess,
            "largest_point_miss_share": float(abs(off(fit.x)[:len(keep)]).max() * POINT)}


def known_range(problem):
    """The same fit on a problem that can be worked out by hand."""
    fit = least_squares(lambda x: [(problem["slope"] * x[0] + problem["size_error"] * x[1] - problem["reading"]) / problem["reading_error"], x[1]], [1.0, 0.0])
    return {"middle": float(fit.x[0]), "deviation": math.sqrt(spread_of(fit)[0, 0])}


def hidden_temperature(problem, folder):
    """Results solved afresh at a temperature and with size errors that the estimate is not told."""
    model = Benchmark()
    points, _, _ = printed(model.system)
    strength = inputs.remanence(model.system, BENCHMARK, problem["temperature_C"])
    motor = benchmark(folder / "hidden", strength, problem["size_errors"])
    made = Benchmark()
    with ProcessPoolExecutor(2) as pool:  # not threads: Gmsh holds one drawing per process
        faults = [pool.submit(fault_of, folder / f"hidden-{warm}", inputs.remanence(model.system, BENCHMARK, warm), problem["size_errors"]) for warm in (20, 120)]
        made.maps[:], made.map_moves[:] = limits.flux_table(motor, motor.motor["operation"]["peak_current"]), 0.0
        faults = [fault.result() for fault in faults]
    torques = made.torques(model.middle, np.zeros(len(SIZES)), np.zeros(len(OTHERS)), points)
    found = estimate(model, points, torques, np.array(faults))
    low, high = found["temperature_range"]
    return {"outside_range": int(not low <= problem["temperature_C"] <= high), "found": found}


def solved_at_the_estimate(problem, folder):
    model = Benchmark()
    points, _, _ = printed(model.system)
    best = json.loads(RESULT.read_text())
    errors, others = {name: best["errors"][name] for name in SIZES}, np.array([best["errors"][name] for name in OTHERS])
    motor = benchmark(folder / "best", best["remanence"], errors)
    predicted = model.torques(best["remanence"], np.array(list(errors.values())), others, points)
    model.maps[:], model.map_moves[:] = limits.flux_table(motor, motor.motor["operation"]["peak_current"]), 0.0
    direct = model.torques(model.middle, np.zeros(len(SIZES)), others, points)
    return {"worst_torque_error_share": float(abs(predicted / direct - 1).max())}


def method_error_carried(_, folder):
    """The method's error behind the stored iron nitride range, against the one that the stored temperature estimate gives."""
    return {"difference_share": abs(json.loads(calibration.INFERRED.read_text()).get("method_error", 0.04) - calibration.method_error(folder))}


def main():
    with tempfile.TemporaryDirectory() as place:
        try:
            Benchmark()
        except (FileNotFoundError, RuntimeError):
            RESPONSES.write_text(json.dumps(responses(Path(place))) + "\n")
    model = Benchmark()
    points, torques, faults = printed(model.system)
    found = estimate(model, points, torques, faults)
    first = len(points[0][3])
    parts = {"first motor only": {"keep": range(first)}, "second motor only": {"keep": range(first, len(torques))}, "torque curves only": {"faults_used": False}}
    others = {name: estimate(model, points, torques, faults, **choice) for name, choice in parts.items()}
    others["coils one slot shorter"] = estimate(Benchmark(coil_pitch=5), points, torques, faults)
    found["checks"] = {name: {key: other[key] for key in ("temperature", "temperature_range", "remanence", "excess", "largest_point_miss_share")} for name, other in others.items()}
    RESULT.write_text(json.dumps({"about": "Inferred, not printed: magnet temperature behind the thesis's NdFeB torque limits. Written by sim/temperature.py. Ranges hold 95 %.", **found}, indent=1) + "\n")
    print(json.dumps(found, indent=1))


if __name__ == "__main__":
    main()
