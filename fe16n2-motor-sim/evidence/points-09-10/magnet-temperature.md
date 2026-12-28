# How warm were the NdFeB magnets?

The thesis does not print it for its torque results. Best estimate: **89 °C, 95 % range 54 to 127 °C** (remanence 1.20 T, 1.14 to 1.26 T).
This is inferred, not measured. The accepted 120 °C lies inside the range and stays the setting of the benchmark checks.

## What went in

- 31 torque points of the two NdFeB motors (Fig. 4.6), each read within 0.5 %. Both motors were taken to be equally warm.
- Two short-circuit currents of L75 at printed temperatures, 1,710 A at 20 °C and 1,640 A at 120 °C (Fig. 4.8), each read within 30 A.
- The reading errors of 11 sizes from the drawing (0.2 mm, or 1°) and of the speed axis (60 rpm). Each is fitted along with the magnet.
- Winding resistance from the printed copper loss (Table 4.3). Magnet strength against temperature from Fig. 3.6.

No allowance was added for unknown things such as the steel grade. The program would widen the range if the results missed by more than the
reading errors explain. They did not: the largest torque miss is 0.7 %.

## Verification

| Check | Result |
|---|---|
| A problem with an answer worked out by hand (`temperature.known_range`) | passes |
| Results made at a hidden 70 °C with four hidden size errors (`temperature.finds_a_known_temperature`) | 70 °C lies in the range found |
| Motor solved afresh at the best value and its sizes (`temperature.solved_at_the_estimate`) | torque within 0.2 % |

The same estimate from other parts of the results:

| Used | Best (°C) | 95 % range (°C) |
|---|---|---|
| **Everything** | **89** | **54 to 127** |
| Torque of L75, and short circuit | 98 | 60 to 137 |
| Torque of L95, and short circuit | 94 | 56 to 132 |
| Torque only | 146 | 90 to above 180, where Fig. 3.6 ends |
| Everything, coils one slot shorter | 78 | 41 to 116 |

## What it rests on

- **The short-circuit currents pull the estimate down from 146 to 89 °C.** With the sizes as read, ours are 4 to 6 % above the thesis's. The fit explains that
  by ribs 0.23 mm and bridges 0.17 mm wider than read. This assumes that SyR-e computes the short circuit as we do. Both ranges share 90 to 127 °C.
- Coils one slot shorter lower it by 12 °C. The thesis does not print the coil pitch.
- Only the thesis's own SyR-e or JMAG files can settle the temperature.

## What it changes for iron nitride

The method that infers the iron nitride magnet finds the NdFeB magnet 8 % weaker than this best estimate. It was 4 % against 120 °C. The iron
nitride range allows for that share, so its upper end rises. The middle does not move.

| | Before | Now |
|---|---|---|
| Remanence | 1.50 T (1.45 to 1.64) | 1.50 T (1.45 to **1.70**) |
| Knee | -192 kA/m (-181 to -221) | -191 kA/m (-181 to **-228**) |
| Area demagnetized by more than 1 % (thesis 5.08 mm²) | 4.88 mm² | 5.09 mm² |
| Area demagnetized by more than 5 % (thesis 1.08 mm²) | 1.05 mm² | 1.05 mm² |

The new upper end is generous. At 1.70 T the motor gives 331 Nm against the thesis's 303 Nm, 9 % too much. The fit puts the NdFeB error down to sizes
read from a drawing, and the iron nitride motor's main sizes are printed.
The check `temperature.reaches_the_iron_nitride_range` now fails if the two estimates drift apart.
