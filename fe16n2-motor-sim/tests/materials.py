"""Made-up materials for testing only. They are not motor data and must never enter a motor run."""
import math

from tests.radial import MU0

STEEL = {"kind": "test_steel", "saturation_T": 2.0, "initial_permeability": 4000.0}
MAGNET = {"kind": "test_magnet", "remanence_T": 1.0, "recoil_permeability": 1.1,
          "knee_A_per_m": -150e3, "slope_after_knee_T_per_A_per_m": 1.2e-5}


def steel_b(h):
    js, mur = STEEL["saturation_T"], STEEL["initial_permeability"]
    return MU0 * h + 2 * js / math.pi * math.atan(math.pi * MU0 * (mur - 1) * h / (2 * js))


def steel_db_dh(h):
    js, mur = STEEL["saturation_T"], STEEL["initial_permeability"]
    scale = math.pi * MU0 * (mur - 1) / (2 * js)
    return MU0 + 2 * js / math.pi * scale / (1 + (scale * h) ** 2)


def magnet_b(h):
    recoil = MU0 * MAGNET["recoil_permeability"]
    knee = MAGNET["knee_A_per_m"]
    if h >= knee:
        return MAGNET["remanence_T"] + recoil * h
    return MAGNET["remanence_T"] + recoil * knee + MAGNET["slope_after_knee_T_per_A_per_m"] * (h - knee)


def magnet_b_after(worst_h, h):
    """B on the recoil line that starts at the worst field the magnet has seen."""
    worst = min(worst_h, h)
    return magnet_b(worst) + MU0 * MAGNET["recoil_permeability"] * (h - worst)
