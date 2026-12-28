"""The thesis motors on their meshes: materials and currents put in place, solved, and turned into torque, flux linkage and voltage."""
import copy
import math
from dataclasses import dataclass

import numpy as np

from sim import field, frames, inputs, mesh, system

AIR = field.linear(1.0)
PERIOD = 2 * mesh.HALF_POLE
STEP_ANGLE = PERIOD / mesh.GAP_STEPS
MAGNET_TILT = {"low": 1, "high": -1}
GAMMA = math.radians(45)  # current angle of the loaded checks, which hold at any angle
PEAK_CURRENT = 717.0


def edge_torque(step, boundary):
    """Torque per metre that one pole passes through the sliding circle, on the part that owns the boundary.

    It is the tangential field times the slope of the potential along the circle. The nodes are even, so the slope is exact for every
    wave that they can carry."""
    nodes = np.array(sorted(row[1:] for row in step.gaps if row[0] == boundary))
    potential, share = nodes[:-1, 1], nodes[:-1, 2].copy()
    share[0] -= nodes[-1, 2]  # the last node is the first one of the next pole
    waves = np.fft.rfft(np.concatenate([potential, -potential]))
    order = np.arange(len(waves)) * math.pi / PERIOD
    slope = np.fft.irfft(1j * order * waves, 2 * len(potential))[:len(potential)]
    return -float(share @ slope)


def join_poles(case):
    """The field repeats with changed sign from one pole to the next, and the rotor may stand at any step."""
    for low, high in (mesh.ROTOR_SIDES, mesh.STATOR_SIDES):
        case.tie(low, high, PERIOD, -1)
    case.slide(mesh.STATOR_GAP, mesh.ROTOR_GAP, PERIOD)


@dataclass
class Answer:
    """One solved position of a whole motor, in SI units."""
    step: field.Step
    motor: "Motor"
    phases: dict
    angle: float  # mechanical

    @property
    def whole(self):
        return self.motor.whole_length()

    def torque(self):
        return self.whole * edge_torque(self.step, mesh.ROTOR_GAP)

    def torque_on_stator(self):
        return self.whole * edge_torque(self.step, mesh.STATOR_GAP)

    def torque_by_stress(self, band):
        """Maxwell stress averaged over the rotor's or the stator's half of the airgap."""
        g, numbers = self.motor.geometry, self.motor.mesh.regions
        return self.whole * self.step.work[numbers[band]][4] / ((g["bore_radius"] - g["rotor_radius"]) / 2)

    def coenergy(self):
        work = np.array(list(self.step.work.values()))
        linked = sum(self.phases[phase] * flux for phase, flux in self.linkages().items())
        return linked - self.whole * work[:, 3].sum()

    def linkages(self):
        return {phase: self.whole * value for phase, value in zip("abc", self.step.linkages)}

    def flux(self):
        return frames.to_rotor(self.linkages(), self.motor.geometry["pole_pairs"] * self.angle)

    def inductances(self):
        """Change of every phase's flux linkage per ampere in every phase, around the solved field."""
        return self.whole * np.array(self.step.incrementals)


class Motor:
    """One motor on one mesh. Materials can be replaced for tests."""

    def __init__(self, name, folder, steel=None, magnet=None, polarity=1, magnets_on=True, temperature=None, change=lambda motor: motor, **shape):
        self.data = inputs.load_system()
        self.motor = change(copy.deepcopy(self.data["motors"][name]))
        self.geometry = self.motor["geometry"]
        self.folder = folder
        self.steel = steel or field.steel(self.data["materials"]["NO27"]["magnetization_curve"])
        self.name, self.magnet, self.polarity, self.magnets_on, self.temperature = name, magnet, polarity, magnets_on, temperature
        self.mesh = mesh.motor_mesh(self.motor, folder / f"{name}.msh", **shape)
        self.slide = mesh.sliding_radius(self.geometry)

    def whole_length(self):
        """Poles times stack length: what turns one metre of one pole into the whole motor."""
        return 2 * self.geometry["pole_pairs"] * self.geometry["stack_length"]

    def magnet_material(self):
        if self.magnet:
            return self.magnet
        magnet = inputs.usable_magnet(self.data, self.motor["magnet_material"])
        strength = inputs.remanence(self.data, self.name, self.temperature) if self.magnets_on else 0.0
        return field.linear_magnet(strength, magnet["recoil_permeability"])

    def place(self, case, copy_name="", turn=0.0, sign=1):
        """Materials and windings of one pole. The next pole is turned, and its magnets and currents are reversed."""
        per_ampere = 1 / (self.geometry["parallel_paths"] * self.geometry["conductor_area"])
        for region in self.mesh.regions:
            part, *where = region.split("_")
            name = region + copy_name
            if region.endswith("iron"):
                case.region(name, self.steel)
            elif part == "magnet":
                along = MAGNET_TILT[where[1]] * (math.pi / 2 - self.motor["magnets"][where[0]]["half_angle"]) + turn
                size = sign * self.polarity
                case.region(name, self.magnet_material(), easy=(size * math.cos(along), size * math.sin(along)))
            else:
                case.region(name, AIR)
            if part == "pin":
                phase, direction = frames.WINDING[int(where[0])]
                case.winding("abc".index(phase), name, sign * direction * per_ampere)

    def case(self):
        """Everything placed on the mesh, with the boundary conditions of data/system.json."""
        case = field.Case(self.mesh)
        self.place(case)
        join_poles(case)
        case.fix(mesh.OUTSIDE)
        if "shaft_air" not in self.mesh.regions:
            case.fix(mesh.SHAFT)
        return case

    def electrical(self, steps):
        return self.geometry["pole_pairs"] * steps * STEP_ANGLE

    def solve(self, *positions, case=None, **options):
        """Each position is the phase currents and the rotor angle in mesh steps. Neighbours in the list start from each other's field."""
        case = case or self.case()
        solved = case.solve(*((1.0, steps * STEP_ANGLE, tuple(phases.values())) for phases, steps in positions), **options)
        return [Answer(step, self, phases, steps * STEP_ANGLE) for step, (phases, steps) in zip(solved, positions)]

    def at(self, d=0.0, q=0.0, steps=0):
        """A position with the currents given in the rotor's frame."""
        return frames.to_phases(d, q, self.electrical(steps)), steps

    def airgap_points(self, count=360):
        radius = (self.geometry["rotor_radius"] + self.slide) / 2
        angles = (np.arange(count) + 0.5) / count * PERIOD - PERIOD / 2
        return [(radius * math.cos(a), radius * math.sin(a)) for a in angles]

    def airgap_field(self, d=0.0, q=0.0):
        case = self.case()
        case.points(self.airgap_points())
        answer, = self.solve(self.at(d, q), case=case)
        return np.array(answer.step.points)[:, 1:3]

    def potential(self, d=0.0, q=0.0):
        file = self.folder / "potential.txt"
        self.solve(self.at(d, q), potential_file=file)
        return np.loadtxt(file)


def loaded(current=PEAK_CURRENT):
    return frames.from_current_angle(current, GAMMA)


def largest_share(difference, whole):
    return float(np.linalg.norm(difference, axis=-1).max() / np.linalg.norm(whole, axis=-1).max()) if np.ndim(whole) > 1 else float(
        abs(difference).max() / abs(whole).max())


def motor_mesh(problem, folder):
    data = inputs.load_system()
    shape = mesh.motor_mesh(data["motors"][problem["motor"]], folder / "motor.msh")
    areas = field.region_areas(shape)
    magnet = sum(area for name, area in areas.items() if name.startswith("magnet"))
    iron = areas["rotor_iron"] + areas["stator_iron"]
    facts = system.facts(data, problem["motor"])
    return {**shape.checks, "airgap_area_m2": areas["rotor_gap"] + areas["stator_gap"], "magnet_area_m2": magnet, "total_area_m2": sum(areas.values()),
            "magnet_area_error_share": abs(magnet * 1e6 / facts["magnet_area_mm2"] - 1), "iron_area_error_share": abs(iron * 1e6 / facts["iron_area_mm2"] - 1)}


def motor_open_circuit(problem, folder):
    motor = Motor(problem["motor"], folder)
    case = motor.case()
    if problem.get("report") == "pole_sides":
        g = motor.geometry
        radii = [*np.linspace(g["shaft_radius"], g["rotor_radius"], 40)[1:-1], *np.linspace(g["bore_radius"], g["stator_outer_radius"], 20)[1:-1]]
        half = mesh.HALF_POLE * (1 - 1e-12)
        case.points([(r * math.cos(a), r * math.sin(a)) for a in (-half, half) for r in radii])
        potential = np.array(motor.solve(motor.at(), case=case)[0].step.points)[:, 0].reshape(2, -1)
        return {"largest_side_mismatch_share": largest_share(potential.sum(axis=0), potential)}
    draw = np.random.default_rng(1)
    radii, angles = draw.uniform(0.045, 0.112, problem["loops"]), draw.uniform(-0.8, 0.8, problem["loops"]) * mesh.HALF_POLE
    case.loops([(r * math.cos(a), r * math.sin(a), 0.004) for r, a in zip(radii, angles)])
    loops = np.array(motor.solve(motor.at(), case=case)[0].step.loops)
    return {"worst_net_flux_share": float((abs(loops[:, 0]) / loops[:, 1]).max())}


def contour(corners, count=400):
    """Midpoints and steps along a closed line given in radius and angle."""
    points, steps = [], []
    for (r1, a1), (r2, a2) in zip(corners, corners[1:] + corners[:1]):
        s = np.linspace(0, 1, count + 1)
        r, a = r1 + (r2 - r1) * s, a1 + (a2 - a1) * s
        line = np.column_stack([r * np.cos(a), r * np.sin(a)])
        points.append((line[1:] + line[:-1]) / 2)
        steps.append(np.diff(line, axis=0))
    return np.concatenate(points), np.concatenate(steps)


def motor_loaded(problem, folder):
    motor = Motor(problem["motor"], folder)
    g = motor.geometry
    current = problem.get("current_A", motor.motor["operation"]["peak_current"])
    d, q = loaded(current)
    case = motor.case()
    lines = []
    if problem.get("loops") == "each slot":
        inner, outer, reach = (motor.slide + 2 * g["bore_radius"]) / 3, g["slot_to_radius"] + 0.003, math.radians(3.7)
        for k in range(6):
            middle = mesh.slot_angle(k)
            points, steps = contour([(inner, middle - reach), (outer, middle - reach), (outer, middle + reach), (inner, middle + reach)])
            case.points(points)
            lines.append(steps)
    step = motor.solve(motor.at(d, q), case=case)[0].step
    work = np.array(list(step.work.values())).sum(axis=0)
    answers = {"converged": int(step.converged), "steps_over_25": max(0, len(step.residuals) - 26),
               "energy_balance_error_share": float(abs(work[0] - work[2]) / work[1])}
    if lines:
        h = np.array(step.points)[:, 3:5].reshape(6, -1, 2)
        found = np.einsum("kij,kij->k", h, np.array(lines))
        wanted = np.array(frames.slot_currents(g, d, q))
        answers["worst_current_error_share"] = float(abs(found - wanted).max() / abs(wanted).max())
    return answers


def motor_superposition(problem, folder):
    steel = field.test_material(problem["steel"])
    d, q = loaded()
    both, magnets = Motor(problem["motor"], folder, steel=steel), Motor(problem["motor"], folder, steel=steel)
    currents = Motor(problem["motor"], folder, steel=steel, magnets_on=False)
    whole = both.potential(d, q)
    return {"largest_difference_share": largest_share(magnets.potential() + currents.potential(d, q) - whole, whole)}


def motor_reversed(problem, folder):
    d, q = loaded()
    forward = Motor(problem["motor"], folder).potential(d, q)
    backward = Motor(problem["motor"], folder, polarity=-1).potential(-d, -q)
    return {"largest_difference_share": largest_share(forward + backward, forward)}


def airgap_change(problem, folder, **shape):
    d, q = loaded()
    changes = []
    for currents in ((0.0, 0.0), (d, q)):
        usual, other = (Motor(problem["motor"], folder, **options).airgap_field(*currents) for options in ({}, shape))
        changes.append(float(np.sqrt(np.mean((usual - other)**2) / np.mean(usual**2))))
    return {"airgap_B_change_share": max(changes)}


def motor_refinement(problem, folder):
    return airgap_change(problem, folder, fineness=2.0)


def motor_boundary_shaft(problem, folder):
    return airgap_change(problem, folder, air_shaft=True)


def motor_boundary_stator_edge(problem, folder):
    return airgap_change(problem, folder, air_ring=True)


def motor_torque_two_ways(problem, folder):
    """Torque from the airgap stress against the change of stored energy when the rotor turns and the currents stay."""
    motor = Motor(problem["motor"], folder)
    differences = []
    for middle in (0, 23):
        phases, _ = motor.at(*loaded(), middle)
        before, here, after = motor.solve(*((phases, middle + side) for side in (-1, 0, 1)))
        energy = (after.coenergy() - before.coenergy()) / (2 * STEP_ANGLE)
        stress = (here.torque_by_stress("rotor_gap") + here.torque_by_stress("stator_gap")) / 2
        differences += [abs(stress / energy - 1), abs(here.torque() / energy - 1)]
    return {"difference_share": max(differences)}


def motor_torque_radii(problem, folder):
    motor = Motor(problem["motor"], folder)
    answer, = motor.solve(motor.at(*loaded(), 23))
    torques = [answer.torque_by_stress("rotor_gap"), answer.torque_by_stress("stator_gap"), answer.torque()]
    return {"difference_share": (max(torques) - min(torques)) / abs(torques[-1])}


def motor_torque_reaction(problem, folder):
    motor = Motor(problem["motor"], folder)
    answer, = motor.solve(motor.at(*loaded(), 23))
    return {"difference_share": abs(answer.torque_on_stator() / answer.torque() + 1)}


def motor_one_or_two_poles(problem, folder):
    motor = Motor(problem["motor"], folder)
    pair = mesh.two_poles(motor.mesh, folder / "pair.msh")
    case = field.Case(pair)
    motor.place(case)
    motor.place(case, "_next", PERIOD, -1)
    for shift in (0, 10):
        case.tie(mesh.STATOR_GAP + shift, mesh.ROTOR_GAP + shift, 0.0, 1)
        case.fix(mesh.OUTSIDE + shift)
        case.fix(mesh.SHAFT + shift)
    for low, high in (mesh.ROTOR_SIDES, mesh.STATOR_SIDES):
        case.tie(high, low + 10, 0.0, 1)
        case.tie(high + 10, low, -2 * PERIOD, 1)
    phases, _ = motor.at(*loaded())
    one, = motor.solve((phases, 0))
    two = Answer(case.solve((1.0, 0.0, tuple(phases.values())))[0], motor, phases, 0.0)
    numbers = pair.regions
    torque_pair = sum(two.step.work[numbers[name]][4] for name in ("rotor_gap", "rotor_gap_next")) / 2
    linked = [abs(two.linkages()[phase] / 2 - value) for phase, value in one.linkages().items()]
    return {"difference_share": max(abs(torque_pair / one.step.work[numbers["rotor_gap"]][4] - 1), max(linked) / max(map(abs, one.linkages().values())))}


def motor_turn_one_pole(problem, folder):
    motor = Motor(problem["motor"], folder)
    here, there = motor.solve(motor.at(*loaded(), 23), motor.at(*loaded(), 23 + mesh.GAP_STEPS))
    flipped = [abs(there.linkages()[phase] + value) for phase, value in here.linkages().items()]
    return {"difference_share": max(abs(there.torque() / here.torque() - 1), max(flipped) / max(map(abs, here.linkages().values())))}


def motor_smooth_rotor(problem, folder):
    """The motor's rotor as one magnet without pockets, in a stator without slots. The share is of the motor's published torque."""
    data = inputs.load_system()
    motor = data["motors"][problem["motor"]]
    g = motor["geometry"]
    shape = mesh.smooth_mesh(g["rotor_radius"], g["bore_radius"], folder / "smooth.msh", g["shaft_radius"], g["stator_outer_radius"], fineness=2)
    magnet = inputs.usable_magnet(data, motor["magnet_material"])
    case = field.Case(shape)
    case.region("rotor", field.linear_magnet(inputs.remanence(data, problem["motor"]), magnet["recoil_permeability"]))
    case.region("stator", field.steel(data["materials"]["NO27"]["magnetization_curve"]))
    case.region("rotor_gap", AIR)
    case.region("stator_gap", AIR)
    join_poles(case)
    case.fix(mesh.OUTSIDE)
    case.fix(mesh.SHAFT)
    steps = case.solve(*((1.0, k * STEP_ANGLE, ()) for k in (0, 1, 37, 90, 211)))
    whole = 2 * g["pole_pairs"] * g["stack_length"]
    return {"difference_share": max(abs(whole * edge_torque(step, mesh.ROTOR_GAP)) for step in steps) / motor["published"]["torque"]}


def current_sheets(problem, folder):
    """Two sine-wave current sheets on ideal iron. The rotor is turned back, so that the stator's wave leads by the given angle."""
    rotor, bore = problem["radii_m"]
    pairs = problem["pole_pairs"]
    if not math.isclose(math.pi / pairs, PERIOD):
        raise ValueError("the mesh holds one pole of an eight-pole machine")
    case = field.Case(mesh.smooth_mesh(rotor, bore, folder / "gap.msh"))
    case.region("rotor_gap", AIR)
    case.region("stator_gap", AIR)
    join_poles(case)
    case.sheet(mesh.SHAFT, pairs, problem["rotor_A_per_m"])
    case.sheet(mesh.OUTSIDE, pairs, problem["stator_A_per_m"])
    step, = case.solve((1.0, -math.radians(problem["electrical_angle_deg"]) / pairs, ()))
    return {"torque_Nm_per_m": 2 * pairs * edge_torque(step, mesh.ROTOR_GAP)}


def motor_winding(problem, _):
    """Compares the winding in use with one worked out from the slot angles alone: each phase fills 60 degrees around its own side."""
    g = inputs.load_system()["motors"][problem["motor"]]["geometry"]
    slots = [g["pole_pairs"] * mesh.slot_angle(k) for k in range(len(frames.WINDING))]
    wrong = 0
    for angle, used in zip(slots, frames.WINDING):
        belts = [(phase, sign) for k, phase in enumerate("abc") for sign in (1, -1)
                 if math.cos(angle - k * frames.THIRD - sign * math.pi / 2) > math.cos(math.radians(30))]
        wrong += belts != [used]
    phase_a = [sign * complex(math.cos(angle), math.sin(angle)) for angle, (phase, sign) in zip(slots, frames.WINDING) if phase == "a"]
    current = problem.get("peak_current_A", PEAK_CURRENT)
    d, q = loaded(current)
    waves = np.array([frames.slot_currents(g, d, q, angle) for angle in (0, math.pi / 2)])
    sums = [abs(sum(frames.to_phases(d, q, angle).values())) for angle in np.linspace(0, 2 * math.pi, 37)]
    return {"phase_sum_A": max(sums), "slots_with_wrong_phase": wrong, "winding_factor": abs(sum(phase_a)) / len(phase_a),
            "peak_slot_current_A": float(np.hypot(*waves).max())}


def with_geometry(**factors):
    def change(motor):
        for name, factor in factors.items():
            motor["geometry"][name] *= factor
        return motor
    return change


def solve_loaded(name, folder, current, change=lambda motor: motor):
    motor = Motor(name, folder, change=change)
    case = motor.case()
    case.points(motor.airgap_points())
    return motor.solve(motor.at(*loaded(current), 23), case=case)[0]


def magnet_h(step):
    rows = np.array(step.magnets)
    return float(rows[:, 3] @ rows[:, 4] / rows[:, 3].sum())


def motor_scaled(problem, folder):
    small = solve_loaded(problem["motor"], folder, PEAK_CURRENT)
    large = solve_loaded(problem["motor"], folder, PEAK_CURRENT * problem["current_scale"], lambda motor: system.resized(motor, problem["length_scale"]))

    def ratio(measure):
        return measure(large) / measure(small)

    def per_length(answer, value):
        return value / answer.motor.geometry["stack_length"]

    return {"torque_per_length_ratio": ratio(lambda a: per_length(a, a.torque())),
            "airgap_B_ratio": ratio(lambda a: float(np.sqrt(np.mean(np.array(a.step.points)[:, 1:3]**2)))),
            "flux_linkage_per_length_ratio": ratio(lambda a: per_length(a, math.hypot(*a.flux()))),
            "magnet_H_ratio": ratio(lambda a: magnet_h(a.step))}


def motor_rewound(problem, folder):
    """Fewer parallel paths put more of the same pins in series."""
    first = solve_loaded(problem["motor"], folder, PEAK_CURRENT)
    second = solve_loaded(problem["motor"], folder, PEAK_CURRENT * problem["current_scale"], with_geometry(parallel_paths=1 / problem["turns_scale"]))
    return {"torque_ratio": second.torque() / first.torque(), "flux_linkage_ratio": math.hypot(*second.flux()) / math.hypot(*first.flux())}


def motor_length_ratio(problem, folder):
    first = solve_loaded(problem["motor"], folder, PEAK_CURRENT)
    second = solve_loaded(problem["motor"], folder, PEAK_CURRENT, with_geometry(stack_length=problem["length_scale"]))
    return {"torque_ratio": second.torque() / first.torque()}


def motor_inductance_symmetric(problem, folder):
    motor = Motor(problem["motor"], folder)
    case = motor.case()
    case.respond()
    matrix = motor.solve(motor.at(*loaded(), 23), case=case)[0].inductances()
    return {"difference_share": float(abs(matrix - matrix.T).max() / abs(matrix).max())}


def motor_inductance_derivative_matches_difference(problem, folder):
    motor = Motor(problem["motor"], folder)
    case = motor.case()
    case.respond()
    phases, steps = motor.at(*loaded(), 23)
    nudge = 0.5
    here, above, below = motor.solve((phases, steps), *(({**phases, "a": phases["a"] + side * nudge}, steps) for side in (1, -1)), case=case)
    difference = np.array([(above.linkages()[phase] - below.linkages()[phase]) / (2 * nudge) for phase in "abc"])
    automatic = here.inductances()[0]
    return {"difference_share": float(abs(automatic - difference).max() / abs(automatic).max())}


def motor_inductance_energy_matches_linkage(problem, folder):
    steel = field.test_material({"kind": "linear", "mu_r": 1000})
    motor = Motor(problem["motor"], folder, steel=steel, magnets_on=False)
    answer, = motor.solve(motor.at(*loaded(), 23))
    linked = sum(answer.phases[phase] * flux for phase, flux in answer.linkages().items()) / 2
    stored = linked * 2 - answer.coenergy()
    return {"difference_share": abs(stored / linked - 1)}
