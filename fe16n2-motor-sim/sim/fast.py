"""The fast model after calibration, and how torque answers to a stronger magnet.

The magnetic circuit of sim/reduced.py gives the shape of the flux linkages. A few field solves give its error, which is smooth in the
currents, so a polynomial through those errors corrects it."""
import math
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from sim import field, frames, inputs, operation
from sim.motor import Motor, loaded
from sim.reduced import Circuit

CURRENTS, ANGLES = (0.25, 0.5, 0.75, 1.0), (0.0, 18.0, 36.0, 54.0, 72.0, 90.0)  # tuning points: shares of the peak current, degrees
UNSEEN = ((0.45, 35.0), (0.8, 12.0), (0.8, 55.0), (0.95, 78.0))  # test points, all between the tuning points


class Calibrated:
    def __init__(self, circuit, peak, solved):
        """solved holds (share, angle, flux d, flux q) of the field solver at every tuning point."""
        self.circuit, self.peak = circuit, peak
        errors = [np.subtract((fd, fq), self.raw(share, angle)) for share, angle, fd, fq in solved]
        self.weights = np.linalg.solve(np.array([self.terms(share, angle) for share, angle, *_ in solved]), errors)

    def raw(self, share, angle):
        return self.circuit.average(*frames.from_current_angle(share * self.peak, math.radians(angle)))[:2]

    @staticmethod
    def terms(share, angle):
        return np.outer(share ** np.arange(len(CURRENTS)), (angle / 90) ** np.arange(len(ANGLES))).ravel()

    def flux(self, share, angle):
        return np.add(self.raw(share, angle), self.terms(share, angle) @ self.weights)


def calibrated_model_errors(problem, folder):
    """Largest errors at the unseen points, as shares of the field solver's largest torque and flux linkage there."""
    machine = Motor(problem["motor"], folder)
    peak, pairs = machine.motor["operation"]["peak_current"], machine.geometry["pole_pairs"]

    def solve(point):
        return (*point, *operation.average_flux(machine, *frames.from_current_angle(point[0] * peak, math.radians(point[1]))))

    tuning = [(share, angle) for share in CURRENTS for angle in ANGLES]
    with ThreadPoolExecutor(4) as pool:
        solved = list(pool.map(solve, [*tuning, *UNSEEN]))
    model = Calibrated(Circuit(inputs.load_system(), problem["motor"]), peak, solved[:len(tuning)])
    exact = np.array([row[2:] for row in solved[len(tuning):]])
    fast = np.array([model.flux(*point) for point in UNSEEN])
    currents = [frames.from_current_angle(share * peak, math.radians(angle)) for share, angle in UNSEEN]
    torques = np.array([[frames.torque(*flux, *current, pairs) for flux, current in zip(rows, currents)] for rows in (exact, fast)])
    return {"worst_torque_error_share": float(abs(torques[1] - torques[0]).max() / abs(torques[0]).max()),
            "worst_flux_error_share": float(np.hypot(*(fast - exact).T).max() / np.hypot(*exact.T).max())}


def motor_sensitivity(problem, folder):
    """Change of torque per tesla of remanence. The solver's field of one ampere in a winding, taken around the solved field with automatic
    derivatives, also says how strongly the magnets push flux through that winding: the two effects are mirror images."""
    pairs = inputs.load_system()["motors"][problem["motor"]]["geometry"]["pole_pairs"]
    system = inputs.load_system()
    remanence, permeability = inputs.remanence(system, problem["motor"]), inputs.usable_magnet(system, "N42UH")["recoil_permeability"]
    d, q = loaded()
    nudge = 0.002

    machine = Motor(problem["motor"], folder)
    position = machine.at(d, q, 23)

    def torque(strength):
        machine.magnet = field.linear_magnet(strength, permeability)
        answer, = machine.solve(position)
        return frames.torque(*answer.flux(), d, q, pairs), answer

    (above, _), (below, _), (_, here) = torque(remanence + nudge), torque(remanence - nudge), torque(remanence)
    spots = np.array(here.step.magnets)
    case = machine.case()
    case.respond()
    case.points(spots[:, 1:3])
    answer, = machine.solve(position, case=case)
    easy = np.zeros((len(spots), 2))
    for name, number in machine.mesh.regions.items():
        if name.startswith("magnet_"):
            _, layer, side = name.split("_")
            along = (1 if side == "low" else -1) * (math.pi / 2 - machine.motor["magnets"][layer]["half_angle"])
            easy[spots[:, 0] == number] = math.cos(along), math.sin(along)
    fields = np.array(answer.step.responses).reshape(3, len(spots), -1)[:, :, 1:3]
    linked = machine.whole_length() * np.einsum("kij,ij,i->k", fields, easy, spots[:, 3]) / (inputs.MU0 * permeability)
    automatic = frames.torque(*frames.to_rotor(dict(zip("abc", linked.tolist())), pairs * answer.angle), d, q, pairs)
    difference = (above - below) / (2 * nudge)
    return {"difference_share": abs(automatic / difference - 1), "torque_per_tesla": automatic}
