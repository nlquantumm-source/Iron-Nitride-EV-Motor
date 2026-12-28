# Points 7 to 10 after rechecking everything

Updated later on 2026-12-27: with the estimated NdFeB temperature the iron nitride range became 1.45 to 1.70 T, see [magnet temperature](magnet-temperature.md).

The magnet curve inferred earlier was wrong. It was fitted to one torque value, which hid an error that the whole torque curve shows.

![Before and after](before-and-after.png)

Left: torque limit at 555 A and 400 V. Right: the inferred magnet curve, with the range of all curves that fit.

| | Before | Now |
|---|---|---|
| Remanence | 1.38 T (1.21 to 1.65) | **1.50 T (1.45 to 1.64)** |
| Knee | -186 kA/m (-173 to -224) | **-192 kA/m (-181 to -221)** |
| Recoil permeability | 1.2 (1.0 to 1.4) | 1.2 (1.0 to 1.4), still not fixed by any result |
| Printed torque values used | 1 | 31, from 5,571 to 14,834 rpm |
| Largest torque error on those 31 | 29 % | 3.4 % |
| Closed-form torque of L75 over the field solver, 717 A and 45° | 1.034 | 1.030 |

## What was rechecked in points 1 to 6

- 63 printed inputs were found again in the thesis text on the cited pages, and 15 more were read again from its figures. All 78 match.
- The drawn rotor agrees with Fig. 6.6: magnet places within about 0.25 mm, layer gap 3.01 mm against 3.0 mm printed.
- The physics checks of points 3 to 6 hold at any magnet temperature, so the temperature mistake did not touch them.

## What was wrong in points 7 to 10

1. **Magnet temperature.** The closed-form model of points 7 and 8 also assumed 20 °C without saying so. It now uses the benchmark's 120 °C.
2. **One torque value.** The solver is 2 to 4 % high on the NdFeB benchmark at every speed. Forcing it to give JMAG's 303 Nm pushed that error into
   the magnet and made it too weak. The torque then came out 29 % high near 15,000 rpm.
3. **Unused results.** The thesis prints the whole torque curve of the iron nitride motor twice (Figs. 5.22 and 6.4). Neither was used.
4. **JMAG's iron losses.** JMAG's torque has losses taken off: 305.5 Nm at 300 rpm falls to 302 Nm at 5,000 rpm. SyR-e's curve is therefore the
   cleaner target.

Each one is now a check that fails by itself: `system.one_magnet_temperature`, `system.no_silent_temperature`, `benchmark.torque_curve`,
`calibration.torque_curve`, and `calibration.finds_a_known_curve`, which now prints all torques 3 % low and still has to find the right magnet.

## Points 7 and 8: closed-form model

All 7 checks pass. Benchmark L75, magnets at 120 °C, closed form against field solver:

| Current, angle | Torque ratio |
|---|---|
| 717 A, 0° | 0.98 |
| 717 A, 15° | 0.99 |
| 717 A, 30° | 1.00 |
| 717 A, 45° | 1.03 |
| 717 A, 60° | 1.09 |
| 717 A, 75° | 1.27 |
| 359 A, 45° | 1.05 |

No-load flux ratio 1.02. Use it for first estimates below about 50°. All limits are judged with the field solver.

## Points 9 and 10: calibration checks

| Check | Thesis | MFEM | Limit | |
|---|---|---|---|---|
| Benchmark torque, 717 A | 304 Nm | 311.1 Nm | 5 % | meets |
| Benchmark voltage, 5,530 rpm | 400 V | 401 V | 5 % | meets |
| Benchmark torque curves, 31 points on two motors | Fig. 4.6 | 1.6 to 4.4 % high | 5 % | meets |
| Benchmark short circuit, 20 and 120 °C | 1,710 and 1,640 A | 1,817 and 1,706 A | 10 % | meets |
| Benchmark demagnetized area | 0 mm² | 0 mm² | 0.1 mm² | meets |
| Iron nitride torque curve, 31 points | Fig. 5.22 | 0.3 to 3.4 % high | 5 % | meets |
| Iron nitride torque, 555 A | 303 Nm | 315.6 Nm (4 % high) | 5 % | meets |
| Area demagnetized by more than 1 % | 5.08 mm² | 4.88 mm² | 30 % | meets |
| Area demagnetized by more than 5 % | 1.08 mm² | 1.05 mm² | 30 % | meets |
| Voltage at 5,500 rpm, SyR-e | 400 V | 404 V | 5 % | meets |
| **Peak voltage at 5,500 rpm, JMAG** | **460 V** | **404 V smooth, 517 V with slot harmonics** | 5 % | **misses** |
| NdFeB magnet found from its own torque curve | 1.153 T at 120 °C | 1.11 T (4 % low) | 5 % | meets |
| Torque search against a closed-form motor | exact | within 0.05 % | 0.05 % | meets |
| Flux map against direct solves | | within 0.4 % | 1 % | meets |
| Known-curve check | 1.42 T | 1.44 T, range holds the true curve | 5 % | meets |
| Fast model at points it was not tuned on | | 0.2 % torque, 0.4 % flux | 2 % | meets |
| Automatic derivative of torque | | agrees to 5 in a million | 0.1 % | meets |
| Results of cases 1713 and 7328 read by the fit | 0 | 0 | 0 | meets |

JMAG's peak depends on its time step, which the thesis does not state. Its 460 V lies between our two values.

## How the new fit works

The shape of SyR-e's torque curve chooses the remanence. A common share is left free, because the solver was already known to be a little high,
and it came out at 1.5 %. Every point must still lie within 5 %. JMAG's two demagnetized areas then set the knee and the slope beyond it.

- Bridges 0.15 mm wider or narrower, the reading error, shift the remanence by 0.02 T. That is in the range.
- Used on the NdFeB motor, the same method finds a magnet 4 % weaker than the accepted one. So the iron nitride magnet may be up to 4 % stronger
  than found. That is in the range too, and is why the range reaches further up than down.
- Winding resistance at 120 °C instead of 20 °C does not shift it.

## Doubts

- The curve is inferred, not measured, and holds only down to about -300 kA/m, the field at the hardest pressed spot.
- The curves at the ends of the range were solved in full. Their 5 % areas miss the thesis by up to 61 %, more than the 30 % aimed for, so the
  ends are generous.
- The worst spot loses 14 % with the middle curve. The thesis says 25 %. It was not fitted, and other curves in the range give up to 25 %.
- SyR-e's 26.9 % damage at 832 A puts its limit near -234 kA/m. The middle curve has lost about 5 % there, so SyR-e's limit may simply sit
  past the start of the knee. The thesis does not say.
- JMAG's own curve lies up to 20 % below SyR-e's near 15,000 rpm. Only part of that can be checked before losses are built at point 11.
- The NdFeB torque curves alone would fit a magnet at about 140 °C (1.11 T) even better than one at 120 °C. The thesis does not state the
  temperature. 120 °C is kept, because it was accepted and is one of the thesis's own short-circuit temperatures.

## Second check, 2026-12-27

Everything was checked again with methods that had not been used before. The magnet stayed at 1.50 T, and three weak spots came up.

| Test | Result |
|---|---|
| All checks of point 10 run again from the saved copy | Same numbers to the last digit |
| SyR-e's curve read again from the picture with another method | All 31 points within 35 rpm and 0.6 Nm |
| Torque limit found by an optimizer instead of a table search | My search was up to 1 % low. **Fixed**, new check `limits.known_motor` |
| Direct solves at six operating points, 9 rotor positions instead of 3 | My flux map was 2.2 % low near 15,000 rpm. **Fixed**, new check `limits.flux_map` |
| The method used on the NdFeB motor | 4 % weak. **Range widened**, new check `calibration.finds_the_benchmark_magnet` |
| Iron losses up to 3.6 kW at 5,000 rpm, friction, hot copper, speeds read 50 rpm low | 1.50 T each time |
| Half of the points, only below 10,000 rpm, only above 9,000 rpm | 1.49 to 1.50 T |
| Solver assumed 3 % high instead of a free share | 1.48 T |
| JMAG's curve instead of SyR-e's, with and without losses | 1.54 T |

The sensitivity rows were run before the two fixes, which moved the middle value from 1.499 to 1.505 T.
