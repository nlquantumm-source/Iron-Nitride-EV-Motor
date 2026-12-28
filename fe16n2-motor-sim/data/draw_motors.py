"""Draws one pole of each motor from data/system.json, to compare with the thesis figures.

Run: PYTHONPATH=. /opt/fe16n2/venv/bin/python -m data.draw_motors thesis-motors.png (needs matplotlib)
"""
import math
import sys

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch, Polygon

from data import pocket
from sim import inputs, system

TITLES = {"L75": "NdFeB benchmark (L75)", "p4-q2-mod": "Main iron nitride motor (p4-q2-mod)",
          "case-1713": "Test motor 1 (case 1713)", "case-7328": "Test motor 2 (case 7328)"}
COLOURS = {"Steel": "#D5D9DE", "Copper pins": "#E0A070", "Magnet": "#2F5F9E", "Air": "white"}
HALF_POLE = 22.5


def arc(radius, start, stop):
    angle = np.radians(np.linspace(start, stop, 200))
    return np.c_[radius * np.cos(angle), radius * np.sin(angle)]


def sector(inner, outer):
    return np.r_[arc(inner, -HALF_POLE, HALF_POLE), arc(outer, HALF_POLE, -HALF_POLE)]


def draw(ax, motor):
    g = motor["geometry"]

    def add(points, part):
        across, up = np.asarray(points)[:, 1] * 1e3, np.asarray(points)[:, 0] * 1e3
        ax.add_patch(Polygon(np.c_[across, up], closed=True, fc=COLOURS[part], ec="#333333", lw=0.6))

    add(sector(g["bore_radius"], g["stator_outer_radius"]), "Steel")
    add(sector(g["shaft_radius"], g["rotor_radius"]), "Steel")
    pins, bore, start, end = int(g["conductors_per_slot"]), g["bore_radius"], g["slot_from_radius"], g["slot_to_radius"]
    half_slot, half_opening, pitch = g["slot_width"] / 2, g["slot_opening"] / 2, (end - start) / pins
    shrink = math.sqrt(g["conductor_area"] / (g["slot_width"] * pitch))
    slot = [[bore, -half_opening], [start, -half_opening], [start, -half_slot], [end, -half_slot],
            [end, half_slot], [start, half_slot], [start, half_opening], [bore, half_opening]]
    for k in range(6):
        angle = math.radians(-18.75 + 7.5 * k)
        turn = np.array([[math.cos(angle), math.sin(angle)], [-math.sin(angle), math.cos(angle)]])
        add(np.array(slot) @ turn, "Air")
        for pin in range(pins):
            middle, half, side = start + (pin + 0.5) * pitch, shrink * pitch / 2, shrink * half_slot
            add(np.array([[middle - half, -side], [middle + half, -side], [middle + half, side], [middle - half, side]]) @ turn, "Copper pins")
    for layer in motor["magnets"].values():
        for mirror in ([1, 1], [1, -1]):
            add(pocket.outline(system.pocket_sizes(layer), 5e-5) * mirror, "Air")
            add(system.magnet_corners(layer) * mirror, "Magnet")


def main(path):
    motors = inputs.load_system()["motors"]
    fig, axes = plt.subplots(2, 2, figsize=(8.2, 9), layout="constrained")
    for ax, (name, title) in zip(axes.flat, TITLES.items()):
        draw(ax, motors[name])
        ax.set(aspect="equal", xlim=(-47, 47), ylim=(25, 121), xlabel="Across the pole (mm)", ylabel="From shaft centre (mm)")
        ax.set_title(title, loc="left")
    fig.legend(handles=[Patch(fc=colour, ec="#333333", lw=0.6, label=part) for part, colour in COLOURS.items()],
               loc="outside lower center", ncols=4, frameon=False)
    fig.savefig(path, dpi=200)


if __name__ == "__main__":
    main(sys.argv[1])
