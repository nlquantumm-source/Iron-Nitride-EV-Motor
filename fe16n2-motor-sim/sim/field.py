"""Runs the C++ field solver on one case and reads its answer."""
import math
import os
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy.interpolate import PchipInterpolator

from sim.inputs import MU0

TOOLS = Path(os.environ.get("FE16N2_TOOLS", "/opt/fe16n2"))
SOLVER = Path(os.environ.get("FE16N2_BUILD", TOOLS / "sim-build")) / "field_solver"
NEVER = -1e30  # a knee that no field reaches


def linear(mu_r):
    return f"linear {mu_r!r}"


def linear_magnet(remanence, mu_r):
    return f"magnet {remanence!r} {mu_r!r} {NEVER!r} {MU0 * mu_r!r}"


def steel(curve):
    """A smooth, never falling curve through the measured points, joined to the slope of air at its end."""
    h, b = np.array(curve).T
    slope = PchipInterpolator(b, h).derivative()(b)
    slope[-1] = 1 / MU0
    return " ".join(["table", str(len(b)), *(f"{x!r}" for row in zip(b.tolist(), h.tolist(), slope.tolist()) for x in row)])


def test_material(spec):
    """Materials that a test spells out. They never come from the system file."""
    if spec["kind"] == "linear":
        return linear(float(spec["mu_r"]))
    if spec["kind"] == "linear_magnet":
        return linear_magnet(float(spec["remanence_T"]), float(spec["mu_r"]))
    if spec["kind"] == "test_steel":
        return f"arctan_steel {spec['saturation_T']!r} {spec['initial_permeability']!r}"
    if spec["kind"] == "test_magnet":
        return (f"magnet {spec['remanence_T']!r} {spec['recoil_permeability']!r} {spec['knee_A_per_m']!r} "
                f"{spec['slope_after_knee_T_per_A_per_m']!r}")
    raise ValueError(f"unknown material {spec['kind']}")


@dataclass
class Step:
    converged: bool
    residuals: list
    work: dict = field(default_factory=dict)  # region number -> integrals of H.B, |H.B|, J A, stored energy and airgap stress, per metre
    magnets: list = field(default_factory=list)  # region, x, y, area, H along, B along, remanence left
    points: list = field(default_factory=list)  # A, Bx, By, Hx, Hy
    loops: list = field(default_factory=list)  # net flux, sum of |flux|
    linkages: list = field(default_factory=list)  # one per winding, Wb per metre
    incrementals: list = field(default_factory=list)  # row k: change of every linkage per ampere in winding k
    responses: list = field(default_factory=list)  # like points, for one ampere in each winding in turn
    gaps: list = field(default_factory=list)  # boundary, angle, A, tangential field times node share


class Case:
    def __init__(self, mesh=None):
        self.mesh, self.lines, self.materials, self.steps = mesh, [], [], [1.0]
        if mesh:
            self.lines.append(f"mesh {mesh.path}")

    def material(self, text):
        if text not in self.materials:
            self.materials.append(text)
        return self.materials.index(text)

    def region(self, name, material, current_density=0.0, easy=None, around=False):
        x, y = easy or (1.0, 0.0)
        self.lines.append(f"region {self.mesh.regions[name]} {self.material(material)} {float(current_density)!r} {int(around)} {float(x)!r} {float(y)!r}")

    def fix(self, boundary, constant=0.0, flux_density=(0.0, 0.0)):
        self.lines.append(f"fix {boundary} {float(constant)!r} {float(flux_density[0])!r} {float(flux_density[1])!r}")

    def tie(self, follower, leader, turn, sign):
        self.lines.append(f"tie {follower} {leader} {turn!r} {sign}")

    def slide(self, follower, leader, period):
        """Joins the stator's side of the airgap circle to the rotor's, at the rotor angle of each step."""
        self.lines.append(f"slide {follower} {leader} {period!r}")

    def sheet(self, boundary, pole_pairs, density, phase=0.0):
        self.lines.append(f"sheet {boundary} {float(pole_pairs)!r} {float(density)!r} {float(phase)!r}")

    def winding(self, number, name, density_per_ampere):
        self.lines.append(f"winding {number} {self.mesh.regions[name]} {float(density_per_ampere)!r}")

    def respond(self):
        self.lines.append("respond")

    def points(self, points):
        self.lines += [f"point {float(x)!r} {float(y)!r}" for x, y in points]

    def loops(self, loops):
        self.lines += [f"loop {float(x)!r} {float(y)!r} {float(radius)!r}" for x, y, radius in loops]

    def solve(self, *steps, potential_file=None):
        """Solves the steps in turn. Magnets remember the worst field from step to step.

        A step is the scale of the region currents, or (scale, rotor angle, winding currents)."""
        words = [f"material {text}" for text in self.materials] + self.lines
        for step in steps or (1.0,):
            scale, angle, currents = step if isinstance(step, tuple) else (step, 0.0, ())
            words.append(" ".join(["step", repr(float(scale)), repr(float(angle)), str(len(currents)), *(repr(float(i)) for i in currents)]))
        if potential_file:
            words.append(f"potential_file {potential_file}")
        return self.parse(self.run(words))

    @staticmethod
    def run(words):
        result = subprocess.run([SOLVER], input="\n".join(words), capture_output=True, text=True, env={**os.environ, "OPENBLAS_NUM_THREADS": "1"})
        if result.returncode:
            raise RuntimeError(result.stderr.strip())
        return result.stdout

    def parse(self, output):
        steps = []
        for line in output.splitlines():
            kind, *words = line.split()
            values = [float(word) for word in words]
            if kind == "step":
                steps.append(Step(bool(values[1]), values[2:]))
            elif kind == "work":
                steps[-1].work[int(values[0])] = values[1:]
            elif kind == "linkage":
                steps[-1].linkages += values
            else:
                getattr(steps[-1], kind + "s").append(values)
        if not all(step.converged for step in steps):
            raise RuntimeError("the field solver did not settle")
        return steps


def region_areas(mesh):
    """Area of every named region as the solver sees it, in square metres."""
    case = Case(mesh)
    for name in mesh.regions:
        case.region(name, linear(1.0))
    names = {number: name for name, number in mesh.regions.items()}
    lines = Case.run([f"material {case.materials[0]}"] + case.lines).splitlines()
    return {names[int(number)]: float(area) for _, number, area in map(str.split, lines)}


def steel_tangents(material, b):
    """dH/dB at B, from automatic differentiation and by hand: each as [xx, xy, yx, yy]."""
    lines = Case.run([f"material {material}", f"tangent {float(b[0])!r} {float(b[1])!r}"]).splitlines()
    return [[float(word) for word in line.split()[1:]] for line in lines]


def newton_order(residuals):
    """How fast the error shrinks near the answer, from the last three sizes that still stand above round-off."""
    sizes = [r for r in residuals if r > 1e-11 * residuals[0]]
    a, b, c = sizes[-3:]
    return math.log(c / b) / math.log(b / a)
