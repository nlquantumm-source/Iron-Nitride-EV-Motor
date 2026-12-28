# Points 1 to 12 rechecked with the V&V workflow

2026-12-28. Order: inputs, verification, physics, validation. One fault was found and fixed, one efficiency point misses its limit, and one gap is open:
nothing has been compared with a measured motor yet.

| Step | Checked | Result | |
|---|---|---|---|
| 1 Units and scale | Every value carries a unit and a source, or the loader refuses it. Areas, masses and turns agree with the thesis | 21 loader checks and 28 system checks | PASS |
| 1 Boundaries | Flux wall at the shaft and stator edge against air there; pole sides mirror each other | airgap field changes less than 0.1 % | PASS |
| 1 Material data | Steel curve against the datasheet; no default values are possible | see `system.steel_curve` | PASS |
| 2 Mesh | Elements twice and half as large, table below | torque 0.03 % and 0.005 %, damaged area at most 5 % on the finer one | PASS |
| 2 Rotor steps, torque | 3 to 90 positions | 0.2 % on both motors; dq torque and airgap stress agree within 0.01 % at 90 | PASS |
| 2 Rotor steps, iron loss | 3 to 90 positions | **had not settled at 10 positions, now 15, within 1 %** | FIXED |
| 2 Solver | Residual of every solve | 1e-11 of the start or less; a solve that has not settled stops the run | PASS |
| 3 Saturation and magnet knee | Nonlinear, exact slopes from automatic differentiation | checked against closed forms | PASS |
| 3 Left out | Loss in the magnets, end effects, friction, heat | magnets: at most 212 W at 5,500 rpm and full current, see below | OPEN |
| 4 Hand calculation | Closed-form circuit against MFEM | torque within 3 % at 45° | PASS |
| 4 New comparison, never fitted | Torque ripple of both motors against Fig. 7.3 | 0.18 (thesis below 0.2) and 0.46 (thesis 0.4 to 0.5) | PASS |
| 4 Against the thesis | Efficiency, 12 points | 11 inside 1 point, one at 1.07 points | **FAIL** |
| 4 Against a measured motor | Nothing: the thesis results are simulations too | | **NOT DONE** |

## The fault: uneven rotor steps

An earlier run with 60 rotor positions per half period gave 2,750 W of iron loss, and was reported as proof that the loss depends on that number. The mesh
has 90 steps in 60 electrical degrees, and 20 stops do not fit into 90. The last step was more than twice as wide as the others and added a false jump.
With even steps the loss settles near 2,320 W. The model had used 10 stops, which gives 2,248 W. It now uses 15.

New checks: `loss.even_rotor_steps`, `loss.settled`, `benchmark.torque_ripple`. While `loss.settled` was written, two meshes shared one file, so it compared a mesh with itself
and reported a change of exactly zero. It now refuses two equal meshes. No other check has two different meshes in one folder at the same time.

## The efficiency miss

At 9,623 rpm and 20 Nm: 0.880 against 0.891, limit 0.010. It passed before only because the loss had not settled. The limit stays. Likely causes and
what is known are in [points 11 and 12](../points-11-12/README.md). Torque, voltage and magnet damage do not use the iron loss.

## Loss in the magnets

An upper bound: each magnet as one uncut block, skin effect ignored. Iron nitride conducts about five times better than NdFeB (0.3 against 1.4 µΩm, the first from a thin film).

| Motor | Point | At most |
|---|---|---|
| p4-q2-mod | 5,500 rpm, 555 A | 212 W |
| p4-q2-mod | 9,623 rpm, 20 Nm | 92 W |
| L75 | 5,500 rpm, 717 A | 84 W |

It is about 0.1 % of the power at full load, but it heats the magnets directly, so the heat stage has to include it.

## Mesh

| Main motor, 555 A, 45° | Elements twice as large | Used | Half as large |
|---|---|---|---|
| Torque, Nm | 315.07 | 315.16 | 315.18 |
| Voltage at 5,500 rpm, V | 395.00 | 395.13 | 395.16 |
| Area that lost more than 1 %, mm² | 5.46 | 5.29 | 5.33 |
| Area that lost more than 5 %, mm² | 0.94 | 1.07 | 1.02 |

## Files

`mesh_study.py` and `magnet_loss_bound.py` made the tables. The checks of points 1 to 10 passed on 2026-12-27, and their code has not changed since.
