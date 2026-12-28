"""Shape of one magnet pocket: four straight edges with rounded corners.

Frame: x runs along the pole's centre line from the shaft centre, y across it. The pocket drawn is the one with y < 0.
"""
import math

import numpy as np

SIZES = ("corner_x", "rib_half", "half_angle", "thickness", "bridge_x", "bridge_y", "bridge_angle",
         "fillet_rib_inner", "fillet_rib_outer", "fillet_bridge_outer", "fillet_bridge_inner")


def meet(p, a, q, b):
    """Point where the line through p at angle a crosses the line through q at angle b."""
    across = math.cos(a) * math.sin(b) - math.sin(a) * math.cos(b)
    t = ((q[0] - p[0]) * math.sin(b) - (q[1] - p[1]) * math.cos(b)) / across
    return np.array([p[0] + t * math.cos(a), p[1] + t * math.sin(a)])


def corners(s):
    """Rib/airgap-side, rib/shaft-side, bridge/shaft-side and bridge/airgap-side corners, before rounding."""
    arm = -math.radians(s["half_angle"])
    a = np.array([s["corner_x"], -s["rib_half"]])
    inward = np.array([math.sin(arm), -math.cos(arm)])
    low = a + s["thickness"] * inward
    bridge, tilt = np.array([s["bridge_x"], s["bridge_y"]]), math.radians(s["bridge_angle"])
    return a, meet(a, 0.0, low, arm), meet(low, arm, bridge, tilt), meet(a, arm, bridge, tilt)


def round_corner(before, corner, after, radius):
    """Start, centre and end of the arc that rounds a corner."""
    u, v = before - corner, after - corner
    u, v = u / np.linalg.norm(u), v / np.linalg.norm(v)
    half = math.acos(np.clip(u @ v, -1, 1)) / 2
    back = radius / math.tan(half)
    middle = (u + v) / np.linalg.norm(u + v)
    return corner + back * u, corner + radius / math.sin(half) * middle, corner + back * v


def arcs(s):
    points = corners(s)
    radii = (s["fillet_rib_outer"], s["fillet_rib_inner"], s["fillet_bridge_inner"], s["fillet_bridge_outer"])
    return [(*round_corner(points[k - 1], points[k], points[(k + 1) % 4], radii[k]), radii[k]) for k in range(4)]


def shortest_edge(s):
    """Straight length left between two rounded corners, for the tightest edge. Below zero the outline crosses itself."""
    points, rounded = corners(s), arcs(s)
    left = []
    for k in range(4):
        edge = points[(k + 1) % 4] - points[k]
        left.append((rounded[(k + 1) % 4][0] - rounded[k][2]) @ edge / np.linalg.norm(edge))
    return float(min(left))


def outline(s, spacing=0.05):
    """Closed outline as points no further apart than the spacing."""
    line = []
    rounded = arcs(s)
    for k, (start, centre, end, radius) in enumerate(rounded):
        a, b = math.atan2(*(start - centre)[::-1]), math.atan2(*(end - centre)[::-1])
        sweep = (b - a + math.pi) % (2 * math.pi) - math.pi
        n = max(2, math.ceil(abs(sweep) * radius / spacing) + 1)
        line += [centre + radius * np.array([math.cos(t), math.sin(t)]) for t in np.linspace(a, a + sweep, n)]
        after = rounded[(k + 1) % 4][0]
        n = max(2, math.ceil(np.linalg.norm(after - end) / spacing) + 1)
        line += [end + (after - end) * t for t in np.linspace(0, 1, n)[1:-1]]
    return np.array(line)


def area(points):
    x, y = points.T
    return abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1))) / 2
