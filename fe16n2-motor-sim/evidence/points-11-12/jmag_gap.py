"""Which single difference turns SyR-e's torque limit into JMAG's? Run from the repository: python evidence/points-11-12/jmag_gap.py

Our torque limit, less our iron loss, is changed in one way at a time. Only points from 6,000 rpm are fitted. The points below are a test.
This explains the thesis's two curves. Nothing here is used by the calculation."""
import csv
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from sim import calibration, inputs, limits

IRON = [(6000, 3.32), (9000, 3.63), (12000, 4.29), (15000, 5.16)]  # rpm, Nm: sim.losses.IronLoss solved at the torque limit, times 1.5
CHANGES = {"nothing": None, "less voltage": (0.85, 1.0), "less current": (0.80, 1.0), "more resistance": (1.0, 12.0), "stronger magnet": (1.0, 1.09)}


def main():
    motor = inputs.load_system()["motors"][calibration.MAIN]
    with tempfile.TemporaryDirectory() as folder:
        torque = calibration.TorqueLimits(Path(folder), motor)
    curve = calibration.inferred_curve()
    pairs, current, resistance, supply = torque.rest
    rows = list(csv.DictReader((HERE.parent / "points-09-10/torque-curve-printed.csv").open()))
    printed = {name: np.array([(float(r["speed_rpm"]), float(r["torque_Nm"])) for r in rows if r["program"] == name]).T for name in ("SyR-e", "JMAG")}
    speeds, jmag = printed["JMAG"]
    fitted = speeds >= 6000
    iron = np.interp(speeds, *zip(*IRON))

    def limit(change="nothing", factor=1.0):
        v, i, r, m = (factor if change == name else 1.0 for name in ("less voltage", "less current", "more resistance", "stronger magnet"))
        fluxes = limits.smooth(torque.table(curve.remanence * m, curve.permeability), torque.current)
        return np.array(limits.torque_limits(fluxes, pairs, current * i, resistance * r, supply * v, speeds))

    base = limit()
    ratio = jmag / np.interp(speeds, *printed["SyR-e"])  # below SyR-e's first corner its torque is constant
    print("speed (rpm)           ", *(f"{x:6.0f}" for x in speeds))
    print("JMAG / SyR-e          ", *(f"{x:6.3f}" for x in ratio))
    for change, bounds in CHANGES.items():
        def left(factor, change=change):
            return (limit(change, factor) - iron) / base - ratio
        factor = 1.0 if bounds is None else minimize_scalar(lambda x, left=left: float((left(x)[fitted]**2).mean()), bounds=bounds, method="bounded").x
        miss = left(factor)
        print(f"{change:16}x{factor:5.3f}", *(f"{x:6.3f}" for x in miss + ratio), f"  typical miss {100 * (miss[fitted]**2).mean()**0.5:.1f} %")


if __name__ == "__main__":
    main()
