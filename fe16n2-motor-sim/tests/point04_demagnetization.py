"""Permanent demagnetization: the magnet must remember the worst field it has seen."""
import math

from tests import materials as mat
from tests.radial import MU0
from tests.spec import PhysicsTest, absolute, rel

INNER, OUTER, PROBE = 0.02, 0.03, 0.021
RECOIL = MU0 * mat.MAGNET["recoil_permeability"]


def h_at(current, radius=PROBE):
    return -current / (2 * math.pi * radius)


def remaining(currents):
    """Remanence left at the probe, then B at the last current."""
    worst = min(h_at(i) for i in currents)
    return {"remanence_left_T": mat.magnet_b_after(worst, 0.0), "B_final_T": mat.magnet_b_after(worst, h_at(currents[-1]))}


def stepped(currents):
    """Second method: walk the current up and down in small steps, keeping only the present state."""
    h, b = 0.0, mat.MAGNET["remanence_T"]
    for target in currents:
        goal = h_at(target)
        steps = 20000
        change = (goal - h) / steps
        for _ in range(steps):
            h += change
            b = min(b + RECOIL * change, mat.magnet_b(h))
    return {"remanence_left_T": b - RECOIL * h, "B_final_T": b}


HISTORIES = {
    "mild_field_no_loss": ("A field that stays before the bend leaves no damage", [10000, 0]),
    "strong_field_then_off": ("After a field past the bend, the magnet returns weaker", [25000, 0]),
    "strong_then_mild": ("A later mild field does not hide or add to the damage", [25000, 12000]),
    "mild_then_strong": ("The order of a mild and a strong field does not matter", [12000, 25000, 12000]),
    "repeated_strong_field": ("Repeating the same field does no further damage", [25000, 0, 25000, 0]),
    "worse_field_adds_damage": ("A stronger second field does add damage", [22000, 0, 26000, 0]),
    "helping_field_does_not_heal": ("A helping field does not restore the magnet", [25000, -8000, 0]),
}


def tests():
    for name, (proves, currents) in HISTORIES.items():
        exact = remaining(currents)
        worst = min(h_at(i) for i in currents)
        lossless = {"remanence_left_T": 1.0, "B_final_T": 1.0 + RECOIL * h_at(currents[-1])}
        if worst < mat.MAGNET["knee_A_per_m"]:
            mistakes = {"no memory, damage forgotten": lossless,
                        "magnet lost completely past the bend": {"remanence_left_T": 0.0}}
        else:
            mistakes = {"damage reported where there is none": {"remanence_left_T": 0.95}}
        yield PhysicsTest(
            id=f"demagnetization.{name}", point=4, proves=proves,
            problem={"kind": "ring_magnet_history", "opposing_currents_A": currents, "radii_m": [INNER, OUTER],
                     "probe_radius_m": PROBE, "material": mat.MAGNET},
            exact=exact, tolerance={"remanence_left_T": rel(2e-3), "B_final_T": rel(2e-3)},
            mistakes=mistakes, second_method=stepped(currents), source="recoil line, by hand")
    current = 23000.0
    edge = current / (2 * math.pi * abs(mat.MAGNET["knee_A_per_m"]))
    share = (edge**2 - INNER**2) / (OUTER**2 - INNER**2)
    cells = 200000
    width = (OUTER - INNER) / cells
    middles = [INNER + (i + 0.5) * width for i in range(cells)]
    counted = sum(r for r in middles if h_at(current, r) < mat.MAGNET["knee_A_per_m"]) / sum(middles)
    yield PhysicsTest(
        id="demagnetization.damaged_share", point=4, proves="The damaged share of the magnet is measured by area, as the thesis reports it",
        problem={"kind": "ring_magnet_history", "opposing_currents_A": [current, 0], "radii_m": [INNER, OUTER],
                 "material": mat.MAGNET, "report": "damaged_share"},
        exact={"damaged_share": share}, tolerance={"damaged_share": absolute(0.01)},
        mistakes={"measured by radius instead of area": {"damaged_share": (edge - INNER) / (OUTER - INNER)},
                  "whole magnet counted if any part is damaged": {"damaged_share": 1.0}, "damage forgotten": {"damaged_share": 0.0}},
        second_method={"damaged_share": counted})
    yield PhysicsTest(
        id="demagnetization.field_across_magnet_ignored", point=4,
        proves="Only the field against the magnetization causes damage, and a rotated magnet gives the same answer",
        problem={"kind": "magnet_block_rotated", "angles_deg": [0, 37, 90], "material": mat.MAGNET},
        exact={"difference_share": 0.0}, tolerance={"difference_share": absolute(1e-3)},
        mistakes={"global axes used": {"difference_share": 0.2}}, source="symmetry")
