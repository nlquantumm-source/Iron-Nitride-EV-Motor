"""Losses and efficiency, counted as SyR-e counts them for the thesis: copper loss with the extra loss of alternating current, and iron loss from
Eq. (10) times 1.5 (p. 82 and 83), loop by loop as in SyR-e's published code (mfiles/evalIronLossFEMM.m, method 2). Friction and loss in the magnets are left out, because the thesis names neither."""
import hashlib
import inspect
import json
import math
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy.interpolate import RectBivariateSpline

from sim import calibration, field, frames, inputs, limits, mesh, temperature
from sim.inputs import MU0
from sim.motor import Motor
from sim.operation import CYCLE, RPM

IRON_FACTOR = 1.5  # p. 83
RAISED = True  # hysteresis is raised by bias_factor. SyR-e does so in release 3.5 of October 2022, the one closest to the thesis, and in later ones
WARM_COPPER = 1.068  # resistance over its value at 20 degC: 5,677 W at 572 A in Table 4.3 against the printed copper mass of 3.82 kg
POSITIONS = 15  # in 60 electrical degrees, so 45 in half a period. With 90 the loss is 1 % higher. The thesis does not print SyR-e's number
SECTOR = math.radians(15)  # two slots: 60 electrical degrees
D_CURRENTS, Q_CURRENTS = (-500.0, -400.0, -300.0, -200.0, -100.0, 0.0), (0.0, 70.0, 140.0, 210.0)  # A, enough for the thesis's 20 to 40 Nm


def even_steps(positions):
    """Rotor positions, in mesh steps, that fill 60 electrical degrees evenly. An uneven number would leave a false jump in the field at the end."""
    if CYCLE % positions:
        raise ValueError(f"{positions} positions do not fit evenly into {CYCLE} mesh steps")
    return range(0, CYCLE, CYCLE // positions)


def rotor_steps(problem):
    steps = [*even_steps(problem["positions"]), CYCLE]
    gaps = [(after - before) * 60 / CYCLE for before, after in zip(steps, steps[1:])]
    try:
        even_steps(problem["uneven_positions"])
    except ValueError:
        return {"largest_gap_deg": max(gaps), "smallest_gap_deg": min(gaps), "uneven_refused": 1}
    return {"largest_gap_deg": max(gaps), "smallest_gap_deg": min(gaps), "uneven_refused": 0}


def copper_loss(problem):
    return {"loss_W": 3 * problem["rms_current_A"]**2 * problem["phase_resistance_ohm"]}


def eddy_loss_in_sheet(thickness, resistivity, peak, frequency):
    """W/m3 while the field passes through the whole sheet, at frequencies whose skin depth is larger than the sheet."""
    return (math.pi * frequency * peak * thickness)**2 / (6 * resistivity)


def eddy_sheet(problem):
    return {"loss_W_per_m3": eddy_loss_in_sheet(problem["thickness_m"], problem["resistivity_ohm_m"], problem["peak_B_T"], problem["frequency_Hz"])}


def hysteresis(steel, frequency, peak):
    return steel["loss_hysteresis"] * frequency**steel["loss_alpha"] * peak**steel["loss_beta"]


def loop_constant(steel):
    """Turns the Steinmetz numbers for sine waves into the loss of a straight piece of any wave (improved generalized Steinmetz equation)."""
    alpha, beta = steel["loss_alpha"], steel["loss_beta"]
    turn = np.linspace(0, 2 * math.pi, 20001)
    return steel["loss_hysteresis"] / ((2 * math.pi)**(alpha - 1) * np.trapezoid(abs(np.cos(turn))**alpha * 2**(beta - alpha), turn))


def loops(wave):
    """Splits a repeating wave of straight pieces into its large loop and the small loops inside it.

    Yields for every loop its height, its middle level, and its pieces as (height, speed); speeds are in T per repeat."""
    wave = np.roll(wave, -int(np.argmax(wave)))
    steps = np.append(np.diff(wave), wave[0] - wave[-1]) * len(wave)
    branches = []  # each: signed height, start level, pieces
    level = wave[0]
    for step in steps:
        height = step / len(wave)
        if height == 0:
            continue
        if branches and branches[-1][0] * height > 0:
            branches[-1][0] += height
            branches[-1][2].append((abs(height), abs(step)))
        else:
            branches.append([height, level, [(abs(height), abs(step))]])
        level += height
        # A branch that is no larger than both of its neighbours is one side of a small loop. The other side is the start of the last branch.
        while len(branches) >= 3 and abs(branches[-2][0]) <= min(abs(branches[-1][0]), abs(branches[-3][0])) * (1 + 1e-12):
            last, back, before = branches.pop(), branches.pop(), branches.pop()
            size, left, own, rest = abs(back[0]), abs(back[0]), [], []
            for part, speed in last[2]:
                inside = min(part, left)
                left -= inside
                if inside > 0:
                    own.append((inside, speed))
                if part - inside > 0:
                    rest.append((part - inside, speed))
            yield size, back[1] + back[0] / 2, back[2] + own
            branches.append([before[0] + back[0] + last[0], before[1], before[2] + rest])
    if branches:
        yield max(abs(branch[0]) for branch in branches), None, [piece for branch in branches for piece in branch[2]]


def bias_factor(level):
    """SyR-e raises the loss of every loop by this, for the average size of the field in tesla."""
    return 1 + 0.65 * abs(level)**2.1


def wave_hysteresis(steel, constant, wave, average=None):
    """W/kg of one field component when its wave repeats once a second. average: size of the whole field, to raise the loss as SyR-e does."""
    alpha, beta = steel["loss_alpha"], steel["loss_beta"]
    total = 0.0
    for size, middle, pieces in loops(wave):
        raised = 1.0 if average is None else bias_factor(average if middle is None else middle)
        total += raised * size**(beta - alpha) * sum(height * speed**(alpha - 1) for height, speed in pieces)
    return constant * total


def field_hysteresis(steel, constant, waves, large_raised):
    """W/kg at every point when the field there repeats once a second, without and with SyR-e's raise. waves: position, point, direction.

    As in SyR-e, the field is split along its main direction and across it. large_raised is true for the stator only: SyR-e raises the large
    loops by the stator's field, which it has set to zero in the rotor, so the rotor's large loops are not raised."""
    angle = np.arctan2(waves[..., 1], waves[..., 0])
    main = np.where(angle < 0, angle + math.pi, angle).mean(axis=0)
    along = waves[..., 0] * np.cos(main) + waves[..., 1] * np.sin(main)
    across = waves[..., 1] * np.cos(main) - waves[..., 0] * np.sin(main)
    average = np.hypot(waves[..., 0], waves[..., 1]).mean(axis=0) * large_raised
    def total(raises):
        return [sum(wave_hysteresis(steel, constant, part[:, k], raised) for part in (along, across)) for k, raised in enumerate(raises)]
    return np.array([total([None] * len(average)), total(average)])


def raised_hysteresis(problem):
    steel = inputs.load_system()["materials"][problem["material"]]
    wave = problem["steady_T"] + problem["swing_T"] * np.sin(np.linspace(0, 2 * math.pi, 400, endpoint=False))
    waves = np.stack([wave, 0 * wave], axis=-1)[:, None]
    rate = problem["frequency_Hz"]**steel["loss_alpha"]
    return {f"{part}_W_per_kg": float(rate * field_hysteresis(steel, loop_constant(steel), waves, part == "stator")[1][0]) for part in ("stator", "rotor")}


def hysteresis_loops(problem):
    steel = inputs.load_system()["materials"][problem["material"]]
    constant, rate = loop_constant(steel), problem["frequency_Hz"]**steel["loss_alpha"]
    sine = problem["sine_T"] * np.sin(np.linspace(0, 2 * math.pi, 400, endpoint=False))
    corners = np.array(problem["corners_T"], dtype=float)
    distance = np.append(0, np.cumsum(abs(np.diff(corners))))
    even = np.interp(np.linspace(0, distance[-1], 480, endpoint=False), distance, corners)
    return {"sine_W_per_kg": rate * wave_hysteresis(steel, constant, sine), "zigzag_W_per_kg": rate * wave_hysteresis(steel, constant, even)}


def eddies(steel, frequency, peak):
    return steel["loss_eddy"] * (frequency * peak)**2


def steel_loss(problem):
    steel = inputs.load_system()["materials"][problem["material"]]
    return {f"W_per_kg_at_{str(float(b)).replace('.', '_')}_T": hysteresis(steel, problem["frequency_Hz"], b) + eddies(steel, problem["frequency_Hz"], b) for b in problem["peak_B_T"]}


def layer_ratio(height, width_share, layers, frequency, resistivity):
    """Dowell: loss of stacked conductors in a slot with alternating current, over their loss with steady current. All carry the same current."""
    if frequency == 0:
        return 1.0
    x = height * math.sqrt(width_share * math.pi * frequency * MU0 / resistivity)
    skin = x * (math.sinh(2 * x) + math.sin(2 * x)) / (math.cosh(2 * x) - math.cos(2 * x))
    near = 2 * x * (math.sinh(x) - math.sin(x)) / (math.cosh(x) + math.cos(x))
    return skin + (layers**2 - 1) / 3 * near


def conductor_layers(problem):
    return {"loss_ratio": layer_ratio(problem["height_m"], problem["width_share"], problem["layers"], problem["frequency_Hz"], problem["resistivity_ohm_m"])}


def pin_size(g):
    """Height and width of one pin: as wide as the slot, with the printed copper area. The thesis does not print the shape. This one gives its extra
    loss for the 6-pin motor, and also for the 8-pin motor (Table 4.3)."""
    return g["conductor_area"] / g["slot_width"], g["slot_width"]


def winding(g, length, copper_mass, speed):
    """Phase resistance with steady current, and the part to add for alternating current, which only the pins inside the slots see."""
    steady = limits.winding_resistance(g, copper_mass) * WARM_COPPER
    inside = g["slots"] * g["conductors_per_slot"] * g["conductor_area"] * length * limits.COPPER_DENSITY / copper_mass
    height, width = pin_size(g)
    ratio = layer_ratio(height, width / g["slot_width"], int(g["conductors_per_slot"]), g["pole_pairs"] * speed / (2 * math.pi), limits.COPPER_RESISTIVITY * WARM_COPPER)
    return steady, steady * inside * (ratio - 1)


def with_iron_current(d, q, flux_d, flux_q, omega, iron_loss):
    """Winding currents once the current that feeds the iron loss is added, in phase with the voltage that the flux induces (SyR-e, calcTnPoint.m)."""
    share = 2 / 3 * iron_loss / (omega * (flux_d**2 + flux_q**2))
    return d - share * flux_q, q + share * flux_d


def winding_current(problem):
    return dict(zip(("d_A", "q_A"), with_iron_current(*(problem[name] for name in ("d_A", "q_A", "flux_d_Vs", "flux_q_Vs", "omega_rad_s", "iron_loss_W")))))


def winding_losses(problem):
    g = {**inputs.load_system()["motors"][problem["motor"]]["geometry"], **problem.get("winding", {})}
    steady, extra = winding(g, problem["length_m"], problem["copper_kg"], problem["speed_rpm"] * RPM)
    return {"steady_loss_W": 1.5 * problem["current_A"]**2 * steady, "extra_loss_W": 1.5 * problem["current_A"]**2 * extra, "extra_over_steady": extra / steady}


def triangles(shape, name):
    """Centre and area of every triangle of one region, from the mesh file."""
    lines = [line.split() for line in Path(shape.path).read_text().splitlines()]
    nodes_at, elements_at = lines.index(["$Nodes"]), lines.index(["$Elements"])
    where = {row[0]: (float(row[1]), float(row[2])) for row in lines[nodes_at + 2:nodes_at + 2 + int(lines[nodes_at + 1][0])]}
    number = str(shape.regions[name])
    corners = np.array([[where[k] for k in row[5:8]] for row in lines[elements_at + 2:elements_at + 2 + int(lines[elements_at + 1][0])] if row[1] == "9" and row[3] == number])
    first, second = corners[:, 1] - corners[:, 0], corners[:, 2] - corners[:, 0]
    return corners.mean(axis=1), abs(first[:, 0] * second[:, 1] - first[:, 1] * second[:, 0]) / 2


def turned(vectors, angle):
    c, s = math.cos(angle), math.sin(angle)
    return np.stack([c * vectors[..., 0] - s * vectors[..., 1], s * vectors[..., 0] + c * vectors[..., 1]], axis=-1)


class IronLoss:
    """Iron loss per electrical frequency for a motor at given currents. The field is probed at the middle of every steel triangle.

    When the rotor turns by two slots, the whole field turns along. So a point's field one sixth of a period later is the present field two
    slots further back, turned. In the rotor's own frame the field simply repeats every sixth of a period."""

    def __init__(self, motor):
        self.motor, self.steel = motor, motor.data["materials"]["NO27"]
        self.constant = loop_constant(self.steel)
        rotor, self.rotor_area = triangles(motor.mesh, "rotor_iron")
        stator, area = triangles(motor.mesh, "stator_iron")
        last = np.arctan2(stator[:, 1], stator[:, 0]) > mesh.HALF_POLE - SECTOR
        self.stator_area = area[last] * area.sum() / 3 / area[last].sum()
        self.rotor_count = len(rotor)
        self.points = np.concatenate([rotor, *(turned(stator[last], -k * SECTOR) for k in range(3))])

    def solve(self, d, q, positions=POSITIONS):
        """Flux linkages, then the eddy loss and the hysteresis loss without and with SyR-e's raise at 1 Hz. The powers of Eq. (10) give other frequencies."""
        case = self.motor.case()
        case.points(self.points)
        answers = self.motor.solve(*(self.motor.at(d, q, step) for step in even_steps(positions)), case=case)
        field_at = np.array([np.array(answer.step.points)[:, 1:3] for answer in answers])
        rotor, stator = field_at[:, :self.rotor_count], field_at[:, self.rotor_count:].reshape(positions, 3, -1, 2)
        half = np.concatenate([turned(stator[:, k], k * SECTOR) for k in range(3)])
        whole = np.concatenate([half, -half])
        length = self.motor.whole_length() * self.steel["density"]
        worse = self.per_kilogram(whole, 1, True)
        inner = self.per_kilogram(rotor, 6, False)
        kinds = [length * (3 * self.stator_area @ outside + self.rotor_area @ inside) for outside, inside in zip(worse, inner)]
        return [*np.mean([answer.flux() for answer in answers], axis=0), *kinds]

    def per_kilogram(self, waves, order, large_raised):
        """waves: position, point, direction, over one repeat of the field. order: repeats in one electrical period."""
        plain, raised = order**self.steel["loss_alpha"] * field_hysteresis(self.steel, self.constant, waves, large_raised)
        parts = abs(np.fft.rfft(waves, axis=0)[1:]) * 2 / len(waves)
        if len(waves) % 2 == 0:
            parts[-1] /= 2
        number = order * np.arange(1, len(parts) + 1)[:, None, None]
        return eddies(self.steel, number, parts).sum(axis=(0, 2)), plain, raised


def loss_settled(problem, folder):
    """Change of the iron loss at 9,623 rpm with more rotor positions, and with another mesh."""
    motors = []
    for fineness in (1.0, problem["other_fineness"]):
        place = folder / str(fineness)  # a folder each: in one folder the second mesh would replace the first
        place.mkdir()
        motors.append(Motor(problem["motor"], place, magnet=magnet_for(problem["motor"]), fineness=fineness))
    usual, other = motors
    if Path(usual.mesh.path).read_bytes() == Path(other.mesh.path).read_bytes():
        raise RuntimeError("the two meshes are the same, so the comparison says nothing")
    steel, frequency = usual.data["materials"]["NO27"], usual.geometry["pole_pairs"] * 9623 / 60

    def loss(motor, positions):
        _, _, eddy, _, hyst = IronLoss(motor).solve(problem["d_A"], problem["q_A"], positions)
        return hyst * frequency**steel["loss_alpha"] + eddy * frequency**2

    with ThreadPoolExecutor() as pool:
        here, finer, rough = pool.map(loss, (usual, usual, other), (POSITIONS, problem["finer_positions"], POSITIONS))
    return {"change_with_positions_share": finer / here - 1, "change_with_mesh_share": rough / here - 1}


def solved_table(motor):
    iron = IronLoss(motor)
    points = [(d, q) for d in D_CURRENTS for q in Q_CURRENTS]
    with ThreadPoolExecutor(4) as pool:
        rows = np.array(list(pool.map(lambda point: iron.solve(*point), points)))
    return rows.reshape(len(D_CURRENTS), len(Q_CURRENTS), 5)


def loss_maps(motor):
    """Solved once and kept beside the solver until the motor, a material or the code behind the maps changes."""
    here = Path(__file__).parent
    inside = [motor.name, motor.motor["geometry"], motor.motor["magnets"], motor.data["materials"], repr(motor.magnet_material()), D_CURRENTS, Q_CURRENTS, POSITIONS]
    inside += [inspect.getsource(part) for part in (IronLoss, loops, wave_hysteresis, field_hysteresis, bias_factor, loop_constant)]
    code = b"".join((here / f"{name}.py").read_bytes() for name in ("field", "mesh", "motor"))
    mark = hashlib.sha256(repr(inside).encode() + code + field.SOLVER.read_bytes()).hexdigest()[:16]
    store = field.SOLVER.parent / f"losses-{mark}.json"
    if not store.exists():
        partial = store.with_suffix(f".{os.getpid()}")
        partial.write_text(json.dumps(solved_table(motor).tolist()))
        partial.replace(store)
    table = np.array(json.loads(store.read_text()))
    return [RectBivariateSpline(D_CURRENTS, Q_CURRENTS, table[:, :, k]) for k in range(5)]


def cheapest_point(maps, motor, speed, torque, supply, raised, iron_factor=IRON_FACTOR):
    """The currents that give the torque within the supply voltage at the least loss."""
    g, steel = motor.geometry, motor.data["materials"]["NO27"]
    steady, extra = winding(g, g["stack_length"], motor.motor["published"]["copper_mass"], speed)
    pairs, omega = g["pole_pairs"], g["pole_pairs"] * speed
    d, q = np.linspace(D_CURRENTS[0], 0, 501), np.linspace(0, Q_CURRENTS[-1], 1051)
    flux_d, flux_q, eddy, plain, raised_loss = (part(d, q) for part in maps)
    hyst = raised_loss if raised else plain
    given = frames.torque(flux_d, flux_q, d[:, None], q, pairs)
    frequency = omega / (2 * math.pi)
    iron = iron_factor * (hyst * frequency**steel["loss_alpha"] + eddy * frequency**2)
    fed_d, fed_q = with_iron_current(d[:, None], q, flux_d, flux_q, omega, iron)
    voltage = math.sqrt(3) * np.hypot((steady + extra) * fed_d - omega * flux_q, (steady + extra) * fed_q + omega * flux_d)
    copper = 1.5 * (fed_d**2 + fed_q**2) * (steady + extra)
    best = None
    for row in range(len(d)):  # torque rises with the q current, so each d current has one q current that fits
        if not given[row, 0] <= torque <= given[row, -1]:
            continue
        def there(values, row=row):
            return float(np.interp(torque, given[row], values[row]))
        if there(voltage) > supply:
            continue
        found = {"d": float(d[row]), "q": float(np.interp(torque, given[row], q)), "copper": there(copper), "iron": there(iron), "voltage": there(voltage)}
        found["loss"] = found["copper"] + found["iron"]
        if best is None or found["loss"] < best["loss"]:
            best = found
    if best is None:
        raise RuntimeError(f"{torque} Nm at {speed / RPM:.0f} rpm cannot be reached")
    return {**best, "extra_copper": best["copper"] * extra / (steady + extra), "efficiency": torque * speed / (torque * speed + best["loss"])}


def magnet_for(name):
    """The benchmark's magnet has the strength inferred by sim/temperature.py. The other motors use the inferred iron nitride curve, straight as in SyR-e."""
    if name == temperature.BENCHMARK:
        strength = json.loads(temperature.RESULT.read_text())["remanence"]
        return field.linear_magnet(strength, inputs.load_system()["materials"]["N42UH"]["recoil_permeability"])
    curve = calibration.inferred_curve()
    return field.linear_magnet(curve.remanence, curve.permeability)


def efficiency_points(problem, folder):
    motor = Motor(problem["motor"], folder, magnet=magnet_for(problem["motor"]))
    maps = loss_maps(motor)
    return {(speed, torque): cheapest_point(maps, motor, speed * RPM, torque, problem["supply_V"], problem.get("raised", RAISED)) for speed, torque in problem["points"]}


def motor_efficiency(problem, folder):
    return {f"efficiency_{speed}_rpm_{torque}_Nm": found["efficiency"] for (speed, torque), found in efficiency_points(problem, folder).items()}
