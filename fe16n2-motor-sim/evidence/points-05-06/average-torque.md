# Why the average torque is above the thesis (NdFeB motor L75)

The thesis prints 304 Nm. MFEM gave 328.6 Nm at 717 A with magnets at 20 °C, a gap of 24 Nm (8 %). No size or material was changed to close it.

## Where the 24 Nm go

| Cause | Effect | Evidence |
|---|---|---|
| Magnets are warm (120 °C, not 20 °C) | about -17.5 Nm | The thesis never states it. Fig. 4.6 shows it, see below |
| SyR-e rounds torque down to a 5.07 Nm grid | up to 5 Nm | Fig. 4.6 is a staircase. "304" means 304.3 to 309.4 Nm |
| Left over at 120 °C | 311.1 Nm: 1.7 Nm (0.6 %) above that band, 2.2 % above the printed level | Smaller than the 3 % that the drawing's reading errors allow |

SyR-e's public code (`MMM_MaxTw.m`, `calcTnPoint.m`) tries a fixed list of torques at each speed and keeps the highest that the current and
voltage allow. The steps in Fig. 4.6 fit 350 Nm divided by 69. The thesis's code version is not known.

## Test on the whole curve

![Torque against speed](benchmark-torque-curve.png)

The true limit crosses a printed level where a flat ends, which gives 31 points on two motors. Supply 400 V, winding resistance from the
thesis's copper mass.

| Case | 75 mm motor, 717 A | 95 mm motor, 572 A |
|---|---|---|
| 20 °C | 7 to 19 % high | 8 to 19 % high |
| 80 °C | 4 to 10 % high | 5 to 10 % high |
| 120 °C | 2 to 4 % high | 2 to 4 % high |
| 20 °C, airgap 0.2 mm wider | 5 to 20 % high | 5 to 19 % high |
| 20 °C, six sizes at their error limit, all lowering torque | 1 to 14 % high | 0 to 15 % high |

Wrong sizes can hide the gap at one point but not over the curve. Warm magnets fit all of it.

## What is still open

- The magnet temperature is inferred, not printed. The thesis's author could confirm it.
- The curve is still 2 to 4 % high at 120 °C. The short-circuit currents, whose temperatures are printed, are 4 to 6 % high too. That points
  to a small remaining size or steel difference.
- Resistance is for copper at 20 °C without skin effect. Hot copper lowers the high-speed torque by 1 to 3 % more.
- Hotter magnets or a wider airgap would give exactly 304 Nm. That would be tuning, so it was not done.

The curve is now a permanent check, `benchmark.torque_curve`, with the 5 % limit at every point. Correction, 2026-12-27: this
page first said that the iron nitride curve is unaffected. That was wrong. See `evidence/points-09-10/recheck.md`.
