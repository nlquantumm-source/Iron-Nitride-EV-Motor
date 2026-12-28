"""Stress in the spinning rotor and steady heat, solved on flat sections with solver/plate_solver.cpp."""
import math
import os
import subprocess

import numpy as np
from scipy.interpolate import LinearNDInterpolator

from data import pocket
from sim import field, inputs, mesh, solids as solids_mesh, system
from sim.operation import RPM

SOLVER = field.SOLVER.with_name("plate_solver")
POISSON = 0.3  # as SyR-e's rotor stress calculation
MAGNET_STIFFNESS = 1e-3  # share of the steel's, as SyR-e's: magnets load the steel with their weight and do not help to carry it


def run(words):
    result = subprocess.run([SOLVER], input="\n".join(words), capture_output=True, text=True, env={**os.environ, "OPENBLAS_NUM_THREADS": "1"})
    if result.returncode:
        raise RuntimeError(result.stderr.strip())
    found = {}
    for line in result.stdout.splitlines():
        kind, *values = line.split()
        found.setdefault(kind, []).append([float(value) for value in values])
    return found


def stress(shape, solids, speed, sides=True):
    """solids: region name -> stiffness, Poisson's ratio, density."""
    words = [f"mesh {shape.path}", f"speed {float(speed)!r}"]
    words += [f"solid {number} " + " ".join(repr(float(value)) for value in solids[name]) for name, number in shape.regions.items()]
    if sides:
        words += [f"slide {boundary} {angle!r}" for boundary, angle in zip(mesh.ROTOR_SIDES, (-mesh.HALF_POLE, mesh.HALF_POLE))]
    return run(words)


def spinning_disc(problem, folder):
    pole = problem.get("part") == "pole"
    shape = solids_mesh.disc_solid(problem["hole_m"], problem["rim_m"], folder / "disc.msh", pole)
    found = stress(shape, {"disc": (182.5e9, problem["poisson"], problem["density"])}, problem["rpm"] * RPM, sides=pole)
    return {"largest_stress_Pa": max(row[3] for row in found["stress"])}


def rotor_stress(motor_name, folder, speed, fineness=1.0, change=lambda motor: motor):
    """Von Mises stress at every mesh corner in the steel: x, y, stress. Also the push on each side of the pole and the largest movement."""
    data = inputs.load_system()
    motor, steel = change(data["motors"][motor_name]), data["materials"]["NO27"]
    shape = solids_mesh.rotor_solid(motor, folder / f"rotor-{fineness}.msh", fineness)
    magnet = (MAGNET_STIFFNESS * steel["stiffness"], POISSON, data["materials"][motor["magnet_material"]]["density"])
    solids = {name: (steel["stiffness"], POISSON, steel["density"]) if name == "rotor_iron" else magnet for name in shape.regions}
    found = stress(shape, solids, speed)
    rows = np.array(found["stress"])
    return {"steel": rows[rows[:, 0] == shape.regions["rotor_iron"], 1:], "sides": [push for _, push in found["side"]], "moved": found["moved"][0][0]}


def first_moment(outline):
    """Integral of x over the inside of a closed outline."""
    x, y = np.asarray(outline).T
    x2, y2 = np.roll(x, -1), np.roll(y, -1)
    return abs(float(((x + x2) * (x * y2 - x2 * y)).sum() / 6))


def pull_of_pole(motor_name, speed):
    """Outward force on one pole per metre, from the drawing's sizes alone."""
    data = inputs.load_system()
    motor = data["motors"][motor_name]
    g, layers = motor["geometry"], motor["magnets"].values()
    whole = 2 * math.sin(mesh.HALF_POLE) * (g["rotor_radius"]**3 - g["shaft_radius"]**3) / 3
    pockets = 2 * sum(first_moment(pocket.outline(system.pocket_sizes(layer), 5e-5)) for layer in layers)
    magnets = 2 * sum(first_moment(system.magnet_corners(layer)) for layer in layers)
    return speed**2 * (data["materials"]["NO27"]["density"] * (whole - pockets) + data["materials"][motor["magnet_material"]]["density"] * magnets)


def rotor_stress_checks(problem, folder):
    speed = problem["rpm"] * RPM
    usual, finer = (rotor_stress(problem["motor"], folder, speed, fineness) for fineness in (1.0, 2.0))
    peaks = [found["steel"][:, 2].max() for found in (usual, finer)]
    carried = sum(abs(push) for push in usual["sides"]) * math.sin(mesh.HALF_POLE)
    return {"stress_change_share": float(abs(peaks[0] / peaks[1] - 1)), "force_error_share": abs(carried / pull_of_pole(problem["motor"], speed) - 1),
            "largest_stress_Pa": float(peaks[1])}


def rib_stress(problem, folder):
    """Average stress across the narrowest part of each radial rib, and the share of the steel's mesh corners above its yield strength."""
    data = inputs.load_system()
    motor, limit = data["motors"][problem["motor"]], problem["yield_Pa"]
    steel = rotor_stress(problem["motor"], folder, problem["rpm"] * RPM)["steel"]
    look = LinearNDInterpolator(steel[:, :2], steel[:, 2])
    found = {}
    for name, layer in motor["magnets"].items():
        reach = np.linspace(layer["corner_x"] - layer["fillet_rib_outer"], layer["corner_x"] - layer["thickness"] / 2, 30)
        across = np.linspace(-1, 1, 81) * layer["rib_half"] * 0.999
        found[f"{name}_rib_Pa"] = float(max(np.nanmean(look(np.full(len(across), x), across)) for x in reach))
    return {"ribs_above_yield": sum(value > limit for value in found.values()), "corners_above_yield_share": float((steel[:, 2] > limit).mean()), **found}


def heated_slab(problem, folder):
    """The solver is proven here and used on no motor: the thesis prints no cooling data."""
    shape = solids_mesh.slab_solid(problem["half_thickness_m"], folder / "slab.msh")
    found = run([f"mesh {shape.path}", f"heated {shape.regions['slab']} {problem['conductivity']!r} {problem['heat_W_per_m3']!r}", f"cold {mesh.OUTSIDE}"])
    return {"hottest_rise_K": found["hottest"][0][0]}
