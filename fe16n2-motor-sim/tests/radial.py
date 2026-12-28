"""Second method for round problems: finite volumes along the radius, independent of the closed forms.

Solves -(1/r)(nu r A')' + nu p^2 A / r^2 = J for A(r) times an angular wave of p pole pairs.
"""
import math

import numpy as np
from scipy.linalg import solve_banded

MU0 = 4e-7 * math.pi


class RadialField:
    def __init__(self, layers, pole_pairs, cells_per_layer=1500):
        """layers: list of (inner radius, outer radius, reluctivity function of r)."""
        edges = [np.linspace(a, b, cells_per_layer + 1) for a, b, _ in layers]
        self.r = np.unique(np.concatenate(edges))
        middles = (self.r[1:] + self.r[:-1]) / 2
        self.nu = np.array([next(nu for a, b, nu in layers if a <= m <= b)(m) for m in middles])
        self.middles = middles
        width = np.diff(self.r)
        stiffness = self.nu * middles / width
        angular = self.nu * pole_pairs**2 * width / middles
        self.diagonal = np.zeros_like(self.r)
        self.diagonal[:-1] += stiffness + angular / 3
        self.diagonal[1:] += stiffness + angular / 3
        self.off = -stiffness + angular / 6
        self.load = np.zeros_like(self.r)

    def add_current_density(self, inner, outer, density):
        inside = (self.middles > inner) & (self.middles < outer)
        share = np.where(inside, density * self.middles * np.diff(self.r) / 2, 0.0)
        self.load[:-1] += share
        self.load[1:] += share

    def add_sheet(self, radius, density):
        self.load[np.argmin(abs(self.r - radius))] += density * radius

    def solve(self, outer_value=None):
        diagonal, load = self.diagonal.copy(), self.load.copy()
        lower, upper = self.off.copy(), self.off.copy()
        if outer_value is not None:
            diagonal[-1], lower[-1], load[-1] = 1.0, 0.0, outer_value
        banded = np.zeros((3, self.r.size))
        banded[0, 1:], banded[1], banded[2, :-1] = upper, diagonal, lower
        self.a = solve_banded((1, 1), banded, load)
        return self

    def potential(self, radius):
        return float(np.interp(radius, self.r, self.a))

    def slope(self, radius):
        return float(np.interp(radius, self.middles, np.diff(self.a) / np.diff(self.r)))
