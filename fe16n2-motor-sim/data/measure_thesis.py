"""Measures the coloured cross-section drawings of the thesis (Figs. 6.3, 6.11a, 6.18a).

Use: measure_thesis.py <folder with images from `pdfimages -png`>
The thesis PDF is not stored here; its address is in system.json.
"""
import math
import sys

import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

from data import pocket

STATOR_RADIUS = 117.5
START = {"inner": [[74.8, 3.2, 51.5, 10.5, 90.2, -19.5, -102, .5, .2, .8, 5.0], [71.5, 3.1, 49.6, 11.5, 88.5, -16, -88, .9, 2.5, .8, 5.5]],
         "outer": [[80.0, 0.9, 51.5, 4.9, 91.3, -13.0, -98, .5, .2, .8, .8]]}
BENCHMARK_START = {"inner": [[58.5, 1.5, 53, 5.2, 72.2, -22, -104, 2.2, 2.2, 1, 1.5]],
                   "outer": [[67.0, 1.0, 58, 2.7, 74.4, -12.5, -96, 1.2, 1.2, .8, 1]]}
LIMITS = ([50, .2, 40, 1, 70, -40, -130, .05, .05, .05, .05], [95, 6, 65, 14, 96, -3, -50, 3, 3, 3, 8])


def load(path):
    image = np.asarray(Image.open(path).convert("RGB")).astype(int)
    r, g, b = image[..., 0], image[..., 1], image[..., 2]
    return {"green": (g > r + 40) & (g > b + 40), "red": (r > g + 60) & (r > b + 60),
            "yellow": (r > 180) & (g > 180) & (b < 150), "dark": r + g + b < 200}


def points(mask):
    y, x = np.where(mask)
    return np.column_stack([x, y]).astype(float)


def frame(masks):
    """Pixel to mm. Some pictures are stretched, so each direction has its own scale.

    Known shape: the stator's 117.5 mm circle, the level pole edge and the pole edge at 45 degrees.
    """
    green = masks["green"]
    base = np.where(green.any(axis=1))[0].max() + 1.0
    rows = [y for y in range(green.shape[0]) if green[y].any()][8:-4]
    rim = np.array([(np.where(green[y])[0].max() + 1.0, y) for y in rows])
    columns = np.where(green.any(axis=0))[0]
    apex = columns[np.argmin([np.argmax(green[:, x]) for x in columns])]
    side = np.array([(x, np.argmax(green[:, x]) - 1.0) for x in columns if columns[0] + 20 < x < apex - 10])

    def misfit(p):
        cx, sx, sy = p
        circle = np.hypot((rim[:, 0] - cx) * sx, (base - rim[:, 1]) * sy) - STATOR_RADIUS
        edge45 = ((side[:, 0] - cx) * sx - (base - side[:, 1]) * sy) / math.sqrt(2)
        return np.concatenate([circle, edge45])

    guess = STATOR_RADIUS / math.sqrt(2) / (base - rim[0, 1])
    fit = least_squares(misfit, [rim[-1, 0] - STATOR_RADIUS / guess, guess, guess], x_scale=[10, .01, .01], loss="soft_l1", f_scale=.1)
    return (fit.x[0], base, fit.x[1], fit.x[2]), float(np.sqrt(np.mean(misfit(fit.x)**2)))


def to_mm(pixels, origin):
    cx, cy, sx, sy = origin
    x, y = (pixels[:, 0] - cx) * sx, (cy - pixels[:, 1]) * sy
    c, s = math.cos(math.pi / 8), math.sin(math.pi / 8)
    return np.column_stack([x * c + y * s, -x * s + y * c])


def edge(mask):
    return mask & ~ndi.binary_erosion(mask)


def fit_pocket(seen, starts):
    """The closest fit found from any of the starting shapes."""

    def misfit(p):
        sizes = dict(zip(pocket.SIZES, p))
        crossing = max(0.0, -pocket.shortest_edge(sizes))
        return np.append(cKDTree(pocket.outline(sizes, 0.15)).query(seen)[0], 100 * crossing)

    fits = [least_squares(misfit, start, bounds=LIMITS, x_scale=[1, 1, 5, 1, 1, 1, 5, .5, .5, .5, 1], diff_step=1e-4,
                          loss="soft_l1", f_scale=.1, ftol=1e-7, xtol=1e-7) for start in starts]
    best = min(fits, key=lambda fit: fit.cost)
    return dict(zip(pocket.SIZES, map(float, best.x))), float(np.sqrt(np.mean(misfit(best.x) ** 2)))


def describe(seen, magnet, half_line, pixel, starts):
    """Fits one layer to the outlines of both arms together."""
    seen, magnet = np.vstack(seen), np.vstack(magnet)
    for cloud in (seen, magnet):
        cloud[:, 1] = -np.abs(cloud[:, 1])
    shape, error = fit_pocket(seen, starts)
    t = math.radians(-shape["half_angle"])
    along = (magnet - pocket.corners(shape)[0]) @ np.array([math.cos(t), math.sin(t)])
    low, high = np.percentile(along, [.5, 99.5])
    return shape | {"magnet_start": float(low + half_line - pixel / 2), "magnet_length": float(high - low + pixel - 2 * half_line),
                    "largest_radius": float(np.hypot(*pocket.outline(shape).T).max()), "fit_error": error}


def crossings(ink, x, y, pixel):
    """Radii where drawn lines cross the pole's centre line."""
    marks = np.sort(x[ink & (np.abs(y) < pixel / 2)])
    return [round(float(part.mean()), 2) for part in np.split(marks, np.where(np.diff(marks) > 1.5 * pixel)[0] + 1)]


def measure_slot(hole, x, y, pixel):
    """Averages all six slots. Each is square to its own centre line; the lines are 7.5 degrees apart."""
    across = []
    for degrees in (-18.75, -11.25, -3.75, 3.75, 11.25, 18.75):
        t = math.radians(degrees)
        u, v = x * math.cos(t) + y * math.sin(t), -x * math.sin(t) + y * math.cos(t)
        near = (np.abs(v) < 6) & (u > 93) & (u < 112)
        across.append(np.column_stack([u[near], v[near], hole[near]]))
    u, v, empty = np.vstack(across).T
    bands = np.arange(94.95, 107, .3)
    widths = np.array([12 * empty[(u >= b) & (u < b + .3)].mean() for b in bands]) - pixel
    column = np.abs(np.abs(v) - 2.6) < .5
    depth = np.array([empty[column & (u >= b) & (u < b + .1)].mean() for b in np.arange(94.95, 110, .1)])
    filled = np.arange(94.95, 110, .1)[depth > .5]
    return {"slot_width_by_radius_mm": [round(float(w), 2) for w in widths], "slot_from_radius_mm": float(filled.min() + pixel / 2),
            "slot_to_radius_mm": float(filled.max() + .1 - pixel / 2)}


def measure(path):
    masks = load(path)
    origin, frame_error = frame(masks)
    pixel = (origin[2] + origin[3]) / 2
    shape = masks["green"].shape
    where = to_mm(np.indices(shape)[::-1].reshape(2, -1).T.astype(float), origin)
    x, y = (where[:, k].reshape(shape) for k in (0, 1))
    radius, inside = np.hypot(x, y), np.abs(np.degrees(np.arctan2(y, x))) < 22.4
    result = {"mm_per_pixel": [round(v, 4) for v in origin[2:]], "frame_error_mm": round(frame_error, 3)}
    result["lines_on_centre_line_mm"] = crossings(masks["dark"] & inside, x, y, pixel)
    labels, count = ndi.label(~masks["green"] & inside & (radius < 94) & (radius > 40))
    seen, magnet = {"inner": [], "outer": []}, {"inner": [], "outer": []}
    for k in range(1, count + 1):
        part = labels == k
        red = part & masks["red"]
        if red.sum() > 100:
            layer = "outer" if red.sum() * pixel**2 < 100 else "inner"
            seen[layer].append(to_mm(points(edge(part)), origin))
            magnet[layer].append(to_mm(points(red), origin))
    for layer in seen:
        result[layer] = describe(seen[layer], magnet[layer], -pixel / 2, pixel, START[layer])
    result |= measure_slot(~masks["green"], x, y, pixel)
    yellow = masks["yellow"] | ndi.binary_dilation(masks["yellow"]) & masks["dark"]
    result["conductor_area_mm2"] = float((masks["yellow"].sum() + yellow.sum()) / 2 * origin[2] * origin[3] / 24)
    return result


def measure_benchmark(path):
    """Fig. 4.2 is a line drawing on a 20 mm grid, so the middle of each line is fitted."""
    image = np.asarray(Image.open(path).convert("RGB")).astype(int)
    r, g, b = image[..., 0], image[..., 1], image[..., 2]
    red = (r > 200) & (g < 128) & (b < 128)
    ink = (r + g + b < 380) | red
    grid = np.where(r[620] < 235)[0][1:-1]
    pixel = float(20 / np.polyfit(range(len(grid)), grid, 1)[0])
    base = float(np.where((r[500:600] < 60).sum(axis=1) > 300)[0].mean() + 500)
    origin = (float(grid[0]), base, pixel, pixel)
    shape = ink.shape
    where = to_mm(np.indices(shape)[::-1].reshape(2, -1).T.astype(float), origin)
    x, y = (where[:, k].reshape(shape) for k in (0, 1))
    level = np.where(ink[int(base) - 6])[0]
    result = {"lines_near_pole_edge_mm": [round(float(part.mean() - origin[0]) * pixel, 2) for part in np.split(level, np.where(np.diff(level) > 1)[0] + 1)],
              "mm_per_pixel": round(pixel, 4), "lines_on_centre_line_mm": crossings(ink, x, y, pixel)}
    cells, count = ndi.label(~ink)
    near_red = ndi.binary_dilation(red, iterations=2)
    small = np.isin(cells, [k for k in range(1, count + 1) if (cells == k).sum() * pixel**2 < 75 and (near_red & (cells == k)).any()])
    disc = np.hypot(*np.indices((9, 9)) - 4) <= 4
    pockets, count = ndi.label(ndi.binary_closing(small, disc))
    line = 4.5
    seen, magnet = {"inner": [], "outer": []}, {"inner": [], "outer": []}
    for k in range(1, count + 1):
        part = pockets == k
        layer = "outer" if part.sum() * pixel**2 < 60 else "inner"
        away = ndi.distance_transform_edt(~part)
        seen[layer].append(to_mm(points(np.abs(away - (line + 1) / 2) <= .5), origin))
        magnet[layer].append(to_mm(points(red & (away < line + 1)), origin))
    for layer in seen:
        result[layer] = describe(seen[layer], magnet[layer], line / 2 * pixel, pixel, BENCHMARK_START[layer])
    return result


if __name__ == "__main__":
    folder = sys.argv[1]
    print("L75 benchmark")
    for key, value in measure_benchmark(f"{folder}/im44-000.png").items():
        print("  ", key, {k: round(float(v), 2) for k, v in value.items()} if isinstance(value, dict) else value)
    for motor, name in (("p4-q2-mod", "im80-000.png"), ("case 1713", "im88-000.png"), ("case 7328", "im92-000.png")):
        print(motor)
        for key, value in measure(f"{folder}/{name}").items():
            print("  ", key, {k: round(float(v), 2) for k, v in value.items()} if isinstance(value, dict) else value)
