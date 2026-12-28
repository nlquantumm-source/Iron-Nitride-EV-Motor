"""The reduced model. First the thesis's design equations, then one pole of a motor as a small magnetic circuit.

The circuit has six stator teeth and six pieces of rotor iron. Every branch is one algebraic law: flux = width * B(H), with H = magnetic
potential drop / length. Sizes come from data/system.json and the steel law is the same curve as in the field solver. Nothing is tuned."""
import math

import numpy as np
from scipy.interpolate import PchipInterpolator

from data import pocket
from sim import field, frames, inputs, mesh, motor
from sim.inputs import MU0
from sim.system import layer_gap, pocket_sizes

TEETH = 6
PITCH = 2 * mesh.HALF_POLE / TEETH


def design_equations(problem):
    """Eqs. (12) and (13): yoke and tooth from the outer radius, the split ratio x and the iron loading b."""
    r, x, b = problem["outer_radius_mm"], problem["x"], problem["b"]
    slots = 6 * problem["pole_pairs"] * problem["slots_per_pole_phase"]
    return {"yoke_mm": r / problem["pole_pairs"] * problem["yoke_factor"] * x * b, "tooth_mm": 2 * math.pi * r / slots * problem["tooth_factor"] * x * b}


def electric_loading(problem):
    """Eq. (18): magnetomotive force per pole of an opposing current, and its load per metre of pole pitch."""
    mmf = 3 / math.pi * problem["winding_factor"] * problem["series_turns"] / problem["pole_pairs"] * problem["d_current_A"]
    return {"mmf_A": mmf, "loading_A_per_m": math.pi / 2 * mmf / problem["pole_pitch_m"]}


def magnet_withstand(problem):
    """Eqs. (16) and (17): the magnet's flux density at no load as a share of its remanence, and the load that brings it to the safe limit."""
    pitch, thickness, span = problem["pole_pitch_m"], problem["insulation_m"], problem["slot_span_rad"]
    gap = problem["layer_width_m"] / thickness * problem["airgap_m"] / pitch * 2 * math.pi / span * math.sin(span / 2)
    share = 1 / (1 + gap)
    load = math.pi / 4 * problem["remanence_T"] / (MU0 * problem["top_mmf_level"]) * thickness / (pitch / 2) * (1 - problem["lowest_safe_share"] / share)
    return {"no_load_share": share, "withstand_A_per_m": load}


def best_current_angle(problem):
    """Largest torque of Eq. (8), with 3/2 in place of the printed 2/3. Setting its slope to zero leaves a quadratic in sin(angle)."""
    flux, current = problem["flux_Wb"], problem["current_A"]
    saliency = (problem["Lq_H"] - problem["Ld_H"]) * current
    sine = 2 * saliency / (flux + math.sqrt(flux**2 + 8 * saliency**2))  # written so that no saliency gives zero
    gamma = math.asin(sine)
    d, q = frames.from_current_angle(current, gamma)
    return {"best_angle_deg": math.degrees(gamma), "torque_Nm": frames.torque(flux + problem["Ld_H"] * d, problem["Lq_H"] * q, d, q, problem["pole_pairs"])}


def steady_short_circuit(problem):
    """With no voltage and little resistance, the d current cancels the magnets' flux linkage."""
    return {"steady_short_circuit_A": problem["flux_Wb"] / problem["Ld_H"]}


class Steel:
    """B(H) through the measured points, odd in H. Beyond the last point it rises as air does."""

    def __init__(self, curve):
        h, b = np.array(curve).T
        self.end_h, self.end_b = h[-1], b[-1]
        self.curve = PchipInterpolator(h, b)
        self.rise = self.curve.derivative()

    def __call__(self, h):
        size = np.abs(h)
        inside = np.minimum(size, self.end_h)
        b = np.where(size < self.end_h, self.curve(inside), self.end_b + MU0 * (size - self.end_h))
        return np.sign(h) * b, np.where(size < self.end_h, self.rise(inside), MU0)


def carter(opening, pitch, airgap):
    """Carter's factor: slot openings make the airgap act wider."""
    ratio = opening / (2 * airgap)
    loss = 4 / math.pi * (ratio * math.atan(ratio) - math.log(math.sqrt(1 + ratio**2)))
    return pitch / (pitch - loss * airgap)


class Circuit:
    """Unknowns: magnetic potential along six stator teeth and in six pieces of rotor iron.

    The slots have straight sides, so a tooth is narrowest at the airgap and saturates there first. It is cut into sections, each with its
    own width.

    The rotor's top iron (above both layers) and middle iron (between them) have a low-angle and a high-angle half. The base iron runs on
    into the next pole, where every potential changes sign, so its two halves are one unknown with opposite signs. Between the airgap and
    the base iron lies a neck, squeezed between the inner pocket and the edge of the pole."""

    SECTIONS = 4
    ROOT, ROTOR = SECTIONS * TEETH, (SECTIONS + 1) * TEETH  # tooth node (level, k) is number level * TEETH + k; level 0 is the tip
    UNKNOWNS = ROTOR + 6

    def __init__(self, system, name, permeability=None, magnets_on=True, temperature=None):
        """permeability replaces the steel's curve by a straight line."""
        parts = system["motors"][name]
        self.g = parts["geometry"]
        self.steel = Steel(system["materials"]["NO27"]["magnetization_curve"])
        if permeability:
            self.steel = lambda h: (MU0 * permeability * h, np.full_like(h, MU0 * permeability))
        magnet = inputs.usable_magnet(system, parts["magnet_material"])
        self.remanence = inputs.remanence(system, name, temperature) if magnets_on else 0.0
        self.recoil = MU0 * magnet["recoil_permeability"]
        self.branches = []
        self.stator()
        self.tips = self.rotor(parts["magnets"])
        g = self.g
        airgap = g["bore_radius"] - g["rotor_radius"]
        radius = mesh.sliding_radius(g)
        self.gap = MU0 * radius / (carter(g["slot_opening"], PITCH * radius, airgap) * airgap)  # permeance per radian

    def rotor_iron(self, piece, side):
        """piece 0 is the top iron, 1 the middle, 2 the base at the airgap, 3 the base below its neck. side 0 is the low-angle half.
        Returns the unknown and its sign."""
        return (self.ROTOR + 2 + piece, 1 - 2 * side) if piece >= 2 else (self.ROTOR + 2 * piece + side, 1)

    def branch(self, start, end, steel_width=0.0, length=1.0, permeance=0.0, fixed=0.0, tooth=None):
        """Flux from start to end = steel_width * B(drop / length) + permeance * drop + fixed, per metre of stack."""
        self.branches.append((start, end, steel_width, length, permeance, fixed, tooth))

    def stator(self):
        g = self.g
        yoke = g["stator_outer_radius"] - g["slot_to_radius"]
        depth = (g["slot_to_radius"] - g["slot_from_radius"]) / self.SECTIONS
        for k in range(TEETH):
            for level in range(self.SECTIONS):
                width = PITCH * (g["slot_from_radius"] + (level + 0.5) * depth) - g["slot_width"]
                self.branch((level * TEETH + k, 1), ((level + 1) * TEETH + k, 1), width, depth, MU0 * g["slot_width"] / depth,
                            tooth=k if level == 0 else None)
            following = (self.ROOT + k + 1, 1) if k < TEETH - 1 else (self.ROOT, -1)
            self.branch((self.ROOT + k, 1), following, yoke, PITCH * (g["slot_to_radius"] + yoke / 2))

    def rotor(self, layers):
        """Returns the angle from the centre of the pole at which each layer meets the airgap."""
        rotor = self.g["rotor_radius"]
        tips = []
        for piece, name in enumerate(("outer", "inner")):
            layer = layers[name]
            outline = pocket.outline(pocket_sizes(layer), 5e-5)
            radius, angle = np.hypot(*outline.T), np.arctan2(outline[:, 1], outline[:, 0])
            bridge = rotor - radius.max()
            thin = angle[radius > rotor - 2 * bridge]  # the bridge counts for as long as it is less than twice its thinnest
            tips.append(-float(angle[radius.argmax()]))
            thickness, magnet = layer["thickness"], layer["magnet_length"]
            air = MU0 * (pocket.area(outline) / thickness - magnet) / thickness
            for side in (0, 1):
                above, surface = self.rotor_iron(piece, side), self.rotor_iron(piece + 1, side)
                below = self.rotor_iron(3, side) if name == "inner" else surface
                self.branch(below, above, permeance=self.recoil * magnet / thickness + air, fixed=self.remanence * magnet)
                self.branch(surface, above, bridge, rotor * float(np.ptp(thin)))
                self.branch(below, above, layer["rib_half"], thickness)
        edge = outline @ [math.sin(mesh.HALF_POLE), math.cos(mesh.HALF_POLE)]  # distance of the inner pocket from the edge of the pole
        beside = np.hypot(*outline[edge < 2 * edge.min()].T)  # the neck, like a bridge, lasts while it is less than twice its thinnest
        self.neck = (float(edge.min()), float(np.ptp(beside)))
        for side in (0, 1):
            self.branch(self.rotor_iron(2, side), self.rotor_iron(3, side), *self.neck)
        inner = pocket.corners(pocket_sizes(layers["inner"]))
        across = [(rotor - layers["outer"]["corner_x"], rotor * tips[0]),
                  (layer_gap(layers["inner"], layers["outer"]), 2 * float(np.linalg.norm(inner[3] - inner[0]))),
                  (inner[1][0] - self.g["shaft_radius"], 2 * mesh.HALF_POLE * (inner[1][0] + self.g["shaft_radius"]) / 2)]
        for piece, (width, length) in zip((0, 1, 3), across):
            self.branch(self.rotor_iron(piece, 0), self.rotor_iron(piece, 1), width, length)
        return tips

    def airgap(self, turn):
        """Permeance from every rotor surface to every tooth, by the arc on which they face each other."""
        top, middle = self.tips
        edges = [-mesh.HALF_POLE, -middle, -top, 0.0, top, middle, mesh.HALF_POLE]
        owners = [self.rotor_iron(piece, side) for piece, side in ((2, 0), (1, 0), (0, 0), (0, 1), (1, 1), (2, 1))]
        for k in range(TEETH):
            centre = -mesh.HALF_POLE + k * PITCH
            for period in range(-2, 3):
                shift = turn + period * 2 * mesh.HALF_POLE
                for low, high, (unknown, sign) in zip(edges, edges[1:], owners):
                    facing = min(high + shift, centre + PITCH / 2) - max(low + shift, centre - PITCH / 2)
                    if facing > 0:
                        yield (unknown, sign * (-1)**period), (k, 1), 0.0, 1.0, self.gap * facing, 0.0, None

    def solve(self, d=0.0, q=0.0, turn=0.0):
        """Flux linkages on the d and q axes at one rotor angle."""
        g = self.g
        electrical = g["pole_pairs"] * turn
        currents = np.array(frames.slot_currents(g, d, q, electrical))
        # Going round a slot changes the magnetomotive force by its current; the next pole has the opposite of this one.
        force = np.concatenate([[0.0], -np.cumsum(currents)[:-1]]) + currents.sum() / 2
        branches = self.branches + list(self.airgap(turn))
        ends = np.zeros((len(branches), self.UNKNOWNS))
        for row, ((a, sign_a), (b, sign_b), *_) in zip(ends, branches):
            row[a] += sign_a
            row[b] -= sign_b
        width, length, permeance, fixed = np.array([branch[2:6] for branch in branches]).T
        source = np.array([0.0 if branch[6] is None else force[branch[6]] for branch in branches])

        def flux(potential):
            drop = ends @ potential + source
            b, rise = self.steel(drop / length)
            return width * b + permeance * drop + fixed, width * rise / length + permeance

        potential = np.zeros(self.UNKNOWNS)
        through, slope = flux(potential)
        size = abs(through).max()
        for _ in range(100):
            residual = ends.T @ through
            if abs(residual).max() < 1e-10 * size:
                break
            step = -np.linalg.solve(ends.T @ (slope[:, None] * ends), residual)
            stretch = 1.0
            # The circuit's energy is convex. Shorten the step while it goes past the lowest point along its way.
            while (ends @ step) @ flux(potential + stretch * step)[0] > 0.5 * abs(residual @ step) and stretch > 1e-9:
                stretch /= 2
            potential = potential + stretch * step
            through, slope = flux(potential)
        else:
            raise RuntimeError("the magnetic circuit did not settle")
        teeth = np.array([value for value, branch in zip(through, branches) if branch[6] is not None])
        first = (teeth[0] - teeth[1:].sum()) / 2
        potentials = first + np.concatenate([[0.0], np.cumsum(teeth[1:])])
        leak = MU0 * ((g["slot_to_radius"] - g["slot_from_radius"]) / (3 * g["slot_width"])
                      + (g["slot_from_radius"] - g["bore_radius"]) / g["slot_opening"])
        potentials += leak * currents
        per_ampere = 2 * g["pole_pairs"] * g["stack_length"] * g["conductors_per_slot"] / g["parallel_paths"]
        linkage = dict.fromkeys("abc", 0.0)
        for (phase, sign), value in zip(frames.WINDING, potentials):
            linkage[phase] += sign * value * per_ampere
        return frames.to_rotor(linkage, electrical)

    def average(self, d=0.0, q=0.0, positions=12):
        """Flux linkages averaged over one torque cycle of 60 electrical degrees, and the torque they give."""
        turns = np.arange(positions) / positions * math.pi / 3 / self.g["pole_pairs"]
        flux_d, flux_q = np.mean([self.solve(d, q, turn) for turn in turns], axis=0).tolist()
        return flux_d, flux_q, frames.torque(flux_d, flux_q, d, q, self.g["pole_pairs"])


def field_average(machine, d=0.0, q=0.0, positions=6):
    """The field solver's flux linkages and torque, averaged over the same 60 electrical degrees."""
    answers = machine.solve(*(machine.at(d, q, 90 // positions * k) for k in range(positions)))
    return (*np.mean([answer.flux() for answer in answers], axis=0).tolist(), float(np.mean([answer.torque() for answer in answers])))


def motor_reduced_against_field(problem, folder):
    circuit, machine = Circuit(inputs.load_system(), problem["motor"]), motor.Motor(problem["motor"], folder)
    d, q = motor.loaded()
    return {"torque_ratio": circuit.average(d, q)[2] / field_average(machine, d, q)[2],
            "open_circuit_flux_ratio": circuit.average()[0] / machine.solve(machine.at())[0].flux()[0]}


def motor_reduced_linear(problem, folder):
    """Without magnets and with steel that never saturates, only the shape of the motor decides the inductances."""
    circuit = Circuit(inputs.load_system(), problem["motor"], permeability=problem["permeability"], magnets_on=False)
    machine = motor.Motor(problem["motor"], folder, steel=field.linear(problem["permeability"]), magnets_on=False)
    current = problem["current_A"]
    return {"Ld_ratio": circuit.average(d=current)[0] / field_average(machine, d=current)[0],
            "Lq_ratio": circuit.average(q=current)[1] / field_average(machine, q=current)[1]}
