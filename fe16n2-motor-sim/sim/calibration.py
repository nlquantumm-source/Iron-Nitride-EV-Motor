"""Infers the iron nitride curve from the results that the thesis prints for its main motor.

The curve has four numbers: remanence, recoil permeability, knee, and slope beyond the knee. They come from two different programs.

SyR-e uses a straight magnet curve, so its whole torque limit from standstill to 15,000 rpm (Fig. 5.22) depends on remanence and
permeability alone. The solver is a few per cent high on the benchmark, by nearly the same share at every speed. So the shape of the torque
limit chooses the remanence, a common share is left free, and every point must still lie within the approved 5 %. Fitting the one torque at
standstill instead would hide that share in the magnet and make it too weak.

JMAG uses the bent curve, so the areas that it reports as demagnetized give the knee and the slope beyond it. Solves with a straight curve
show how hard every spot of the magnets is pressed. A spot that loses the share s of its remanence sits at H = knee - s Br / (slope -
recoil slope). It is relieved in turn, because a weaker spot demagnetizes itself less: by relief * s Br / mu0. So the area that loses more
than s is the area that a straight curve presses beyond

    knee - s Br (1 / (slope - recoil slope) + relief / mu0).

The straight solves only propose a curve. Solves with the bent curve itself correct the proposal until they give the wanted areas.

The permeability stays a range, 1.0 to 1.4: each value has a remanence that fits equally well."""
import hashlib
import inspect
import itertools
import json
import math
import tempfile
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

from sim import field, frames, inputs, limits, operation
from sim.inputs import MU0
from sim.motor import Motor

MAIN, BENCHMARK = "p4-q2-mod", "L75"
REMANENCES, PERMEABILITIES = (0.9, 1.15, 1.4, 1.65, 1.7), (1.0, 1.2, 1.4)
POSITIONS = 6
RELIEF = 0.42  # found from two bent solves of the main motor, at reliefs of 0.3 and 0.6
# How far the solver's results may lie from the printed ones for a curve to count as fitting. The limits were approved with the plan.
TORQUE_LIMIT, AREA_LIMITS = 0.05, (0.70, 1.30)
MAP_REMANENCES, MAP_PERMEABILITIES = (1.35, 1.65), (1.0, 1.4)  # flux maps; between them the torque limits are straight lines within 0.5 %
BRIDGE_ERROR = 0.02  # T: bridges 0.15 mm wider or narrower, the reading error of the drawing, shift the remanence by this much
TEMPERATURE = Path(__file__).resolve().parent.parent / "data/magnet_temperature.json"
MIDDLE = 1.2
CLOSE = 0.05
INFERRED = Path(__file__).resolve().parent.parent / "data/inferred_magnet.json"
REGION, AREA, STRENGTH, LEFT = 0, 3, 4, 6  # columns of a solved magnet point


@dataclass(frozen=True)
class Curve:
    remanence: float
    permeability: float
    knee: float  # A/m
    bend: float  # slope beyond the knee less the recoil slope, T per A/m

    def material(self):
        recoil = MU0 * self.permeability
        return f"magnet {self.remanence!r} {self.permeability!r} {self.knee!r} {recoil + self.bend!r}"


def cycle(motor, d, q, positions=POSITIONS):
    return motor.solve(*(motor.at(d, q, operation.CYCLE // positions * k) for k in range(positions)))


def straight_solve(folder, motor_name, current, remanence, permeability):
    """Best angle, torque, voltage per rad/s, and the magnet area in order of the worst field that it sees."""
    motor = Motor(motor_name, Path(folder), magnet=field.linear_magnet(remanence, permeability))
    angle = operation.best_angle(motor, current)
    d, q = frames.from_current_angle(current, angle)
    answers = cycle(motor, d, q)
    flux = np.mean([answer.flux() for answer in answers], axis=0)
    points = np.array([answer.step.magnets for answer in answers])
    worst = points[:, :, STRENGTH].min(axis=0)
    order = np.argsort(worst)
    area = np.cumsum(points[0, order, AREA]) * 1e6
    shares = np.geomspace(0.05, area[-1], 200)
    return {"angle": angle, "torque": frames.torque(*flux.tolist(), d, q, motor.geometry["pole_pairs"]),
            "pressed": np.interp(shares, area, worst[order]).tolist(), "areas": shares.tolist()}


def fingerprint(current):
    """Changes whenever anything behind the table changes, so that no stale table is ever read."""
    here = Path(__file__).parent
    system = json.loads(inputs.SYSTEM_FILE.read_text())
    inside = [system["motors"][MAIN]["geometry"], system["motors"][MAIN]["magnets"], system["materials"]["NO27"], current,
              POSITIONS, inspect.getsource(cycle), inspect.getsource(straight_solve)]
    parts = [field.SOLVER, here.parent / "data/pocket.py", *(here / f"{name}.py" for name in ("field", "frames", "inputs", "mesh", "motor", "operation", "system"))]
    return hashlib.sha256(json.dumps(inside).encode() + b"".join(part.read_bytes() for part in parts)).hexdigest()[:16]


class StraightTable:
    """Solves with a straight curve on a grid of remanence and permeability, with smooth interpolation between them."""

    def __init__(self, folder, current):
        grid = hashlib.sha256(repr((REMANENCES, PERMEABILITIES)).encode()).hexdigest()[:8]
        store = field.SOLVER.parent / f"straight-{fingerprint(current)}-{grid}.json"
        if not store.exists():
            jobs = [(br, mu) for br in REMANENCES for mu in PERMEABILITIES]
            places = [folder / f"straight-{k}" for k in range(len(jobs))]
            for place in places:
                place.mkdir()
            with ProcessPoolExecutor(4) as pool:
                rows = list(pool.map(straight_solve, places, *zip(*((MAIN, current, *job) for job in jobs))))
            partial = store.with_suffix(f".{folder.name}")
            partial.write_text(json.dumps(rows))
            partial.replace(store)
        rows = json.loads(store.read_text())
        self.areas = np.array(rows[0]["areas"])
        self.values = np.array([[row["angle"], row["torque"], *row["pressed"]] for row in rows]).reshape(len(REMANENCES), len(PERMEABILITIES), -1)

    def at(self, remanence, permeability):
        """Polynomials through every grid point. Returns the angle, the torque and the field that each area share is pressed beyond."""
        def weights(nodes, x):
            return np.array([np.prod([(x - other) / (node - other) for other in nodes if other != node], axis=0) for node in nodes])
        row = np.einsum("i,j,ijk->k", weights(REMANENCES, remanence), weights(PERMEABILITIES, permeability), self.values)
        return row[0], row[1], row[2:]

    def predict(self, curve, relief=RELIEF):
        _, torque, pressed = self.at(curve.remanence, curve.permeability)
        areas = {}
        for name, share in (("area_1", 0.01), ("area_5", 0.05)):
            beyond = curve.knee - share * curve.remanence * (1 / curve.bend + relief / MU0)
            areas[name] = float(np.exp(np.interp(beyond, np.maximum.accumulate(pressed), np.log(self.areas))))
        return {"torque": float(torque), **areas}

    def curve_for(self, remanence, permeability, areas, relief=RELIEF):
        """The knee and the bend that give the wanted areas. Nothing is left to choose, so the bend can come out impossible: then None."""
        pressed = self.at(remanence, permeability)[2]
        first, fifth = (float(np.interp(math.log(areas[name]), np.log(self.areas), pressed)) for name in ("area_1", "area_5"))
        softness = (first - fifth) / (0.04 * remanence) - relief / MU0
        if softness <= 0:
            return None
        return Curve(remanence, permeability, first + 0.01 * remanence * (softness + relief / MU0), 1 / softness)


def map_solve(folder, name, current, remanence, permeability):
    folder.mkdir()
    return [table.tolist() for table in limits.flux_table(Motor(name, folder, magnet=field.linear_magnet(remanence, permeability)), current)]


class TorqueLimits:
    """The motor's torque limit for any straight magnet curve, from flux maps at four of them."""

    def __init__(self, folder, motor, name=MAIN, remanences=MAP_REMANENCES, permeabilities=MAP_PERMEABILITIES):
        current = motor["operation"]["peak_current"]
        inside = [limits.CURRENTS, limits.ANGLES, limits.POSITIONS, remanences, permeabilities, inspect.getsource(limits.flux_table)]
        if name != MAIN:
            inside += [name, motor["geometry"], motor["magnets"]]
        store = field.SOLVER.parent / f"maps-{fingerprint(current)}-{hashlib.sha256(repr(inside).encode()).hexdigest()[:8]}.json"
        if not store.exists():
            jobs = itertools.product(remanences, permeabilities)
            maps = [map_solve(folder / f"map-{k}", name, current, *job) for k, job in enumerate(jobs)]
            partial = store.with_suffix(f".{folder.name}")
            partial.write_text(json.dumps(maps))
            partial.replace(store)
        maps = json.loads(store.read_text())
        self.maps = np.array(maps).reshape(len(remanences), len(permeabilities), *np.shape(maps[0]))
        g = motor["geometry"]
        self.rest = (g["pole_pairs"], current, limits.winding_resistance(g, motor["published"]["copper_mass"]), limits.SUPPLY)
        self.current, self.remanences, self.permeabilities = current, remanences, permeabilities

    def table(self, remanence, permeability):
        """The flux map at any magnet strength and permeability."""
        def weights(ends, x):
            share = (x - ends[0]) / (ends[-1] - ends[0]) if len(ends) > 1 else 0.0
            return (1 - share, share)[:len(ends)]
        return np.einsum("i,j,ij...->...", weights(self.remanences, remanence), weights(self.permeabilities, permeability), self.maps)

    def at(self, remanence, permeability, speeds):
        return np.array(limits.torque_limits(limits.smooth(self.table(remanence, permeability), self.current), *self.rest, speeds))

    def shares(self, remanence, permeability, printed):
        """The solver's torque limit over the printed one, at every printed corner."""
        speeds, torques = printed.T
        return self.at(remanence, permeability, speeds) / torques

    def remanence(self, permeability, printed):
        """The remanence whose torque limit has the printed shape. The common share is left free."""
        def spread(strength):
            shares = self.shares(strength, permeability, printed)
            return float(shares.std() / shares.mean())
        found = minimize_scalar(spread, bounds=self.remanences, method="bounded", options={"xatol": 1e-3})
        if min(abs(found.x - end) for end in self.remanences) < 0.01:
            raise RuntimeError("the remanence lies at the end of the solved range")
        return float(found.x)

    def fits(self, remanence, permeability, printed):
        return bool(abs(self.shares(remanence, permeability, printed) - 1).max() <= TORQUE_LIMIT)


def bent_solve(folder, curve, angle, current, motor_name=MAIN, positions=POSITIONS):
    """The whole nonlinear problem. Damage builds up over one torque cycle and stays."""
    motor = Motor(motor_name, Path(folder), magnet=curve.material())
    d, q = frames.from_current_angle(current, angle)
    answers = cycle(motor, d, q, positions)
    flux = np.mean([answer.flux() for answer in answers], axis=0).tolist()
    points = np.array(answers[-1].step.magnets)
    loss = 1 - points[:, LEFT] / curve.remanence
    return {"torque": frames.torque(*flux, d, q, motor.geometry["pole_pairs"]), "flux": flux, "currents": (d, q),
            "area_1": float(points[loss > 0.01, AREA].sum() * 1e6), "area_5": float(points[loss > 0.05, AREA].sum() * 1e6), "worst_loss": float(loss.max())}


def line_voltage_waveform(motor, d, q, speed, every=2):
    """Voltage between two phases over one electrical cycle, from the change of flux linkage between rotor positions. Solves one sixth of the
    cycle: 60 electrical degrees later the phases swap places and change sign.

    JMAG steps through time, so its printed peak voltage holds the slot harmonics. Eq. (5), which SyR-e uses, leaves them out."""
    steps = range(0, operation.CYCLE, every)
    parts = [steps[k:][:-(-len(steps) // 4)] for k in range(0, len(steps), -(-len(steps) // 4))]
    with ThreadPoolExecutor(4) as pool:
        solved = pool.map(lambda part: motor.solve(*(motor.at(d, q, k) for k in part)), parts)
        sixth = np.array([list(answer.linkages().values()) for part in solved for answer in part])
    phases = []
    for _ in range(6):
        phases.append(sixth)
        sixth = -sixth[:, [1, 2, 0]]
    line = np.vstack(phases) @ [1, -1, 0]
    time = math.radians(360 / len(line)) / (motor.geometry["pole_pairs"] * speed)
    return (np.roll(line, -1) - line) / time


def printed_results(system, motor_name=MAIN):
    """The fit asks for results here only, and only for the main motor."""
    published = system["motors"][motor_name]["published"]
    return {"limits": np.array(published["torque_limit"]) / (operation.RPM, 1.0),
            "areas": {"area_1": published["demagnetized_area_1_percent"] * 1e6, "area_5": published["demagnetized_area_5_percent"] * 1e6}}


def infer(printed, folder, permeability=MIDDLE):
    """The fitting curve in the middle, its own solved results, and the range of every number over all curves that fit."""
    motor = inputs.load_system()["motors"][MAIN]
    current = motor["operation"]["peak_current"]
    table, torque = StraightTable(folder, current), TorqueLimits(folder, motor)
    remanence, wanted = torque.remanence(permeability, printed["limits"]), printed["areas"]
    aim = dict(wanted)
    for attempt in range(6):
        curve = table.curve_for(remanence, permeability, aim)
        if curve is None:
            raise RuntimeError("no curve of this kind gives these results")
        place = folder / f"bent-{attempt}"
        place.mkdir()
        solved = bent_solve(place, curve, table.at(remanence, permeability)[0], current)
        if all(abs(solved[name] / wanted[name] - 1) <= CLOSE for name in wanted):
            break
        aim = {name: aim[name] * wanted[name] / solved[name] for name in wanted}
    else:
        raise RuntimeError("the fit did not settle")
    weak = method_error(folder)
    fitting = []
    for mu in np.linspace(*MAP_PERMEABILITIES, 5).tolist():
        best = torque.remanence(mu, printed["limits"])
        good = [br for br in np.arange(best - 0.08, best + 0.081, 0.01).tolist() if torque.fits(br, mu, printed["limits"])] or [best]
        for br in np.linspace(min(good) - BRIDGE_ERROR, max(good) * (1 + weak) + BRIDGE_ERROR, 5).tolist():
            for shares in itertools.product(np.linspace(*AREA_LIMITS, 7), repeat=2):
                areas = {name: aim[name] * share for name, share in zip(wanted, shares)}
                if areas["area_5"] < areas["area_1"] and (found := table.curve_for(br, mu, areas)):
                    fitting.append(found)
    spread = {name: [min(getattr(one, name) for one in fitting), max(getattr(one, name) for one in fitting)] for name in asdict(curve)}
    return curve, solved, spread, fitting, weak


def band(curves, strengths):
    """Lowest and highest flux density over all fitting curves at each field strength."""
    values = np.array([[one.remanence + MU0 * one.permeability * h + one.bend * min(h - one.knee, 0) for h in strengths] for one in curves])
    return [[h, low, high] for h, low, high in zip(strengths, values.min(axis=0).tolist(), values.max(axis=0).tolist())]


def inferred_curve():
    return Curve(**json.loads(INFERRED.read_text())["curve"])


def fit_main_motor(system, folder):
    return infer(printed_results(system), folder)


def motor_fits_main(problem, folder):
    """Performance with the inferred curve, solved afresh."""
    curve = inferred_curve()
    straight = Motor(problem["motor"], folder, magnet=field.linear_magnet(curve.remanence, curve.permeability))
    angle = operation.best_angle(straight, problem["current_A"])
    solved = bent_solve(folder, curve, angle, problem["current_A"], problem["motor"])
    smooth = frames.line_voltage(*solved["flux"], *solved["currents"], 0.0, problem["speed_rpm"] * operation.RPM, straight.geometry["pole_pairs"])
    return {"torque_Nm": solved["torque"], "area_1_percent_mm2": solved["area_1"], "area_5_percent_mm2": solved["area_5"],
            "voltage_V": smooth, "smooth_voltage_V": smooth}


def infer_curve_from_made_up_results(problem, folder):
    """Results are made with a known curve, handed to the fit without it, and compared."""
    hidden = problem["hidden_curve"]
    curve = Curve(hidden["remanence_T"], hidden["recoil_permeability"], hidden["knee_kA_per_m"] * 1e3, 1.5e-6)
    motor = inputs.load_system()["motors"][problem["motor"]]
    current, speeds = motor["operation"]["peak_current"], printed_results({"motors": {MAIN: motor}})["limits"][:, 0]
    made = bent_solve(folder, curve, StraightTable(folder, current).at(curve.remanence, curve.permeability)[0], current)
    maps = map_solve(folder / "hidden", MAIN, current, curve.remanence, curve.permeability)
    torques = np.array(limits.torque_limits(limits.smooth(np.array(maps), current), *TorqueLimits(folder, motor).rest, speeds))
    printed = {"limits": np.column_stack([speeds, problem["printed_share"] * torques]), "areas": {name: made[name] for name in ("area_1", "area_5")}}
    found, _, spread, *_ = infer(printed, folder)
    outside = any(not low <= getattr(curve, name) <= high for name, (low, high) in spread.items())
    return {"true_curve_outside_range": int(outside), "remanence_T": found.remanence}


def benchmark_magnet(problem, folder):
    """The method that finds the iron nitride magnet, used on the motor whose magnet the thesis prints."""
    motor = inputs.load_system()["motors"][problem["motor"]]
    corners = np.array(problem["torque_limit"], dtype=float)
    torque = TorqueLimits(folder, motor, problem["motor"], (1.05, 1.31), (problem["recoil_permeability"],))
    return {"remanence_T": torque.remanence(problem["recoil_permeability"], corners)}


def method_error(folder):
    """How much too weak the method finds the benchmark's magnet, against its best estimate from all results. The estimate explains this by errors in
    sizes read from the benchmark's drawing. The main motor's sizes are mostly printed, so carrying the whole share over is generous."""
    motor = inputs.load_system()["motors"][BENCHMARK]
    magnet = inputs.load_system()["materials"]["N42UH"]
    corners = json.loads(TEMPERATURE.with_name("magnet_temperature_evidence.json").read_text())[BENCHMARK]["torque_limit"]["points"]
    place = folder / "benchmark"
    place.mkdir(exist_ok=True)
    found = benchmark_magnet({"motor": BENCHMARK, "recoil_permeability": magnet["recoil_permeability"], "torque_limit": corners}, place)["remanence_T"]
    return json.loads(TEMPERATURE.read_text())["remanence"] / found - 1


class Watched(dict):
    """Counts every look at a motor's printed results."""
    looks = 0

    def __getitem__(self, name):
        Watched.looks += 1
        return super().__getitem__(name)


def fit_reads(_, folder):
    """Runs the whole fit while the printed results of the two test motors are watched."""
    load = inputs.load_system

    def watched():
        system = load()
        for name, motor in system["motors"].items():
            if name not in (MAIN, BENCHMARK):  # the method is tried on the benchmark first
                motor["published"] = Watched(motor["published"])
        return system

    inputs.load_system = watched
    try:
        fit_main_motor(watched(), folder)
    finally:
        inputs.load_system = load
    return {"unseen_results_read": Watched.looks}


def main():
    """Fits the main motor, solves the curves at the ends of the range in full, and writes data/inferred_magnet.json."""
    system = inputs.load_system()
    with tempfile.TemporaryDirectory() as place:
        folder = Path(place)
        curve, solved, spread, fitting, weak = fit_main_motor(system, folder)
        ends = {f"{side} {name}": pick(fitting, key=lambda one: getattr(one, name)) for name in ("remanence", "knee", "bend") for side, pick in (("lowest", min), ("highest", max))}
        current = system["motors"][MAIN]["operation"]["peak_current"]
        table = StraightTable(folder, current)
        places = [folder / f"end-{k}" for k in range(len(ends))]
        for each in places:
            each.mkdir()
        with ProcessPoolExecutor(4) as pool:
            checks = list(pool.map(bent_solve, places, ends.values(), [table.at(one.remanence, one.permeability)[0] for one in ends.values()], [current] * len(ends)))
    keep = ("torque", "area_1", "area_5", "worst_loss")
    INFERRED.write_text(json.dumps({
        "about": "Inferred, not measured: the iron nitride curve that makes this solver reproduce the thesis's main motor. Written by sim/calibration.py.",
        "valid": "Only down to the field of the hardest pressed spot, about -300 kA/m. The motor says nothing about the curve beyond it.",
        "units": {"remanence": "T", "permeability": "ratio", "knee": "A/m", "bend": "T per A/m, slope beyond the knee less the recoil slope"},
        "curve": asdict(curve), "range": spread, "band": band(fitting, [-5000.0 * k for k in range(57)]), "method_error": weak, "results": {name: solved[name] for name in keep}, "printed": {name: value for name, value in printed_results(system).items() if name == "areas"},
        "torque_limit_shares": TorqueLimits(folder, system["motors"][MAIN]).shares(curve.remanence, curve.permeability, printed_results(system)["limits"]).tolist(),
        "ends_solved": {name: {"curve": asdict(one), **{key: check[key] for key in keep}} for (name, one), check in zip(ends.items(), checks)}}, indent=1) + "\n")


if __name__ == "__main__":
    main()
