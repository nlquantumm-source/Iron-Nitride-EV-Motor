"""Hand calculations for Stage 0, before any new simulation. Run: python evidence/stage-0/feasibility.py. SI units; sources are in README.md beside it."""
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MU0, KOE, MGOE = 4e-7 * math.pi, 1e6 / (4 * math.pi), 1e5 / (4 * math.pi)  # H/m; 1 kOe in A/m; 1 MGOe in J/m3
CASES = {  # polarization T, K1 J/m3
    "measured film, typical (Ji: 1.0 MJ/m3)": (2.39, 1.0e6), "lowest uniaxial film value (Kita: 0.44)": (2.39, 0.44e6),
    "highest film value (Takahashi: 2.0 for K1+K2)": (2.39, 2.0e6), "Nd2Fe14B, Js 1.61 T, field 76 kOe": (1.61, 0.5 * 1.61 * 76 * KOE)}
EXCHANGE = 281e-3 * 1.602e-19 * 1e-20 * 1.75e6 / (2 * 2.09 * 9.274e-24)  # J/m: iron's measured spin-wave stiffness of 281 meV A^2, not iron nitride's


def largest_product(remanence, permeability, knee, bend):
    """Largest -B H on a curve that is straight to the knee and steeper beyond it."""
    def b(h):
        return remanence + MU0 * permeability * h + min(h - knee, 0) * bend
    return max((max(-b(h) * h, 0), h) for h in (-1e2 * k for k in range(1, 15000)) if b(h) > 0)


def main():
    print(f"exchange stiffness borrowed from iron: {EXCHANGE * 1e12:.1f} pJ/m")
    for name, (js, k1) in CASES.items():
        ms = js / MU0
        field, hardness = 2 * k1 / ms, math.sqrt(k1 / (MU0 * ms**2))
        print(f"{name}: mu0Ha {field:.2f} T = {field / MU0 / 1e3:.0f} kA/m = {field / MU0 / KOE:.1f} kOe, hardness {hardness:.2f}, "
              f"limit {js**2 / 4 / MU0 / 1e3:.0f} kJ/m3 = {js**2 / 4 / MU0 / MGOE:.0f} MGOe, exchange length {math.sqrt(2 * EXCHANGE / (MU0 * ms**2)) * 1e9:.1f} nm, "
              f"wall width {math.sqrt(EXCHANGE / k1) * 1e9:.1f} nm")
    motor = json.loads((ROOT / "data/inferred_magnet.json").read_text())["curve"]
    product, at = largest_product(*(motor[name] for name in ("remanence", "permeability", "knee", "bend")))
    br, mu, knee = motor["remanence"], motor["permeability"], motor["knee"]
    at_knee = br + MU0 * mu * knee
    print(f"thesis magnet as inferred: Br {br:.2f} T, (BH)max {product / 1e3:.0f} kJ/m3 = {product / MGOE:.0f} MGOe at {at / 1e3:.0f} kA/m; "
          f"knee at {at_knee:.2f} T, permeance coefficient there {-at_knee / MU0 / knee:.1f}")
    print(f"field that would bring this magnet to B = 0 on a straight line: {br / MU0 / mu / 1e3:.0f} kA/m")
    # The hand magnetic circuit of one pole: both magnet layers and one airgap, all current against the magnets, steel without resistance.
    g = {name: value["value"] for name, value in json.loads((ROOT / "data/system.json").read_text())["motors"]["p4-q2-mod"]["geometry"].items()}
    thickness, gap, factor = (10.5 + 4.9) * 1e-3, (g["bore_radius"] - g["rotor_radius"]) * 1e-3, 0.966
    for current in (0, 555, 1110):
        push = 1.5 * 4 / math.pi * factor * g["series_turns"] / (2 * g["pole_pairs"]) * current
        h = -(push + br * gap / MU0) / (thickness + mu * gap)
        print(f"{current} A against the magnets: average magnet field {h / 1e3:.0f} kA/m, B {br + MU0 * mu * h:.2f} T, margin to the knee {(h - knee) / 1e3:.0f} kA/m")


if __name__ == "__main__":
    main()
