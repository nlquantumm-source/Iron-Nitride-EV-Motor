# Points 11 and 12: stress, losses, limits and heat

Corrected on 2026-12-27 after three misses were looked into. The pins and the rotor's iron loss were our mistakes. JMAG's lower torque is a
difference between the thesis's own two programs. No input was tuned. See "The three misses" below.

Rechecked on 2026-12-28 with [the V&V workflow](../v-and-v/README.md): the iron loss is now solved at 15 rotor positions, where it has settled. One of
the 12 efficiency points then misses its limit: 0.880 against 0.891. The limit was not widened.

Main motor: p4-q2-mod with the inferred iron nitride curve. Limits marked "my pick" are not from a source.

## What was added

| Part | How | Program |
|---|---|---|
| Rotor stress | One spinning pole, flat (plane stress), linear steel. Magnets add weight and carry nothing, as in SyR-e | MFEM, `solver/plate_solver.cpp` |
| Field for the losses | 15 rotor positions, field read in every steel triangle | MFEM, `solver/field_solver.cpp` |
| Iron loss | Thesis Eq. (10) and Table 3.1, counted loop by loop as SyR-e's October 2022 release does, times the thesis's 1.5 | Python on the MFEM field |
| Copper loss | Printed copper mass, plus Dowell's formula for alternating current in stacked pins | Python formula |
| Voltage and current limits | 400 V, 555 A, and at most 555 A straight against the magnets | MFEM field, Python search |
| Heat | The solver passes a problem with a known answer. It is used on no motor, because the thesis prints no cooling data | MFEM |

Friction and loss in the magnets are left out: the thesis says it counts direct-current, alternating-current and iron loss (p. 82).

## Limits: met

Freshly solved points at the best currents. The cap comes from SyR-e's rule that at most 1 % of the magnet may be damaged: 555 A against
the magnets damages 0.86 %, 480 A 0.26 %.

| Speed (rpm) | Torque (Nm) | d current (A) | q current (A) | Voltage (V) |
|---|---|---|---|---|
| 1,000 | 314.5 | -366 | 417 | 78 |
| 5,000 | 314.5 | -366 | 417 | 372 |
| 7,000 | 257.4 | -499 | 244 | 399 |
| 9,000 | 193.2 | -529 | 167 | 399 |
| 11,000 | 148.3 | -541 | 124 | 399 |
| 13,000 | 113.4 | -547 | 93 | 399 |
| 15,000 | 83.9 | -551 | 68 | 398 |

## Rotor stress at 15,000 rpm: ribs hold, two corners need care

- Average stress across the ribs: 138 MPa (inner) and 201 MPa (outer). Yield strength is 420 MPa (Fig. 3.5).
- Local peak: 894 MPa where the outer side of a rib meets its pocket. 0.3 % of the mesh corners are above yield. The steel is taken as linear, so
  this is not a real stress but a sign that the corner yields locally.
- The peak depends on a corner radius of 0.15 mm that was read from a drawing with an error of 0.1 mm. It is not a firm number. The averages are.
- The peak changes by 2.4 % on a mesh twice as fine, and the forces balance within 0.001 %.
- The thesis itself calls the smaller rib slightly undersized and widens it from 1.57 to 2 mm in its next design (p. 68).

## The three misses: what was wrong, the fix, and why it is right

### 1. Extra copper loss: wrong pin shape, fixed

Our pins were 2.10 mm high and 3.58 mm wide, the slot's proportions. They are now as wide as the slot, 1.63 mm high and 4.6 mm wide, with the same
printed copper area. Table 4.3, losses in W at 9,623 rpm:

| Motor | Thesis | Before | Now |
|---|---|---|---|
| 6-pin L95 | 1,500 | 2,411 | 1,465 |
| 8-pin at the 6-pin motor's torque | 928 | 1,352 | 980 |
| 8-pin at its own limit | 1,131 | 1,648 | 1,194 |

Why it is right: the 8-pin motor was never used to choose the shape, and it agrees within 6 %. (Its two rows share one ratio, so they count as one test.)
What stays open: the shape is inferred. In SyR-e's October 2022 release the user types in the pin's width, and the thesis does not print it. No room for
insulation is left, so a real motor would differ a little. New check: `loss.eight_pins`.

### 2. Efficiency at 9,623 rpm: rotor loss counted differently from SyR-e, fixed

- SyR-e raises the loss of large field loops by 1 + 0.65 B^2.1, with B taken from the stator's field. In the rotor that field is set to zero
  (`simulate_xdeg.m`, `evalIronLossFEMM.m`), so the rotor's large loops are not raised. Ours were. Check: `loss.raise_as_in_syre`.
- SyR-e adds the current that feeds the iron loss to the winding current (`calcTnPoint.m`, step 5). Ours left it out. Check: `loss.iron_current`.

Why it is right: both were read in SyR-e's code of 7 October 2022, the release closest to the thesis, and not chosen to fit. The thesis does not
name its release. The rule for the rotor looks like a slip in SyR-e. It is followed because the aim is to reproduce the thesis.

**Still open.** With enough rotor positions the point is 0.880 against 0.891, just outside the limit of 1 point. The other 11 points are inside.
About 270 W of 2,740 W are more than the thesis has. Iron loss at 9,623 rpm and 20 Nm, same currents:

| Rotor positions per half period | 9 | 15 | 30 | **45** | 90 | 270 |
|---|---|---|---|---|---|---|
| Iron loss, W | 1,748 | 2,093 | 2,248 | **2,296** | 2,315 | 2,321 |

**Correction.** This page said earlier that 60 positions give 2,750 W and an efficiency of 0.864. That was wrong. 60 positions do not fit evenly on the mesh,
so the last step was too wide and added a false jump. The loss does settle, near 2,320 W. `loss.even_rotor_steps` now refuses uneven steps, and
`loss.settled` checks that the loss has settled.

Not chosen because it would fit better: 15 positions give 2,093 W, which would bring this point close to the thesis. The thesis does not print SyR-e's number, so
this is a possible cause and not a proven one. A magnet at the weak end of its range, with 15 A less against it, also lowers the loss, to 2,013 W.

### 3. JMAG's lower torque at high speed: not our mistake, likely cause found

Our torque follows SyR-e's within 3.4 %. One change at a time was put into our model, less our iron loss, and fitted to JMAG's curve from 6,000 rpm
(`python evidence/points-11-12/jmag_gap.py`):

| Single change | Best fit | Typical miss |
|---|---|---|
| Iron loss only | | 5.6 % |
| More winding resistance | 3.9 times | 3.3 % |
| Less voltage | 3.1 % less | 2.7 % |
| Less current | 3.1 % less | 2.4 % |
| **Stronger magnet** | **2.2 % stronger** | **0.6 %** |

| Speed (rpm) | 3,000 | 9,000 | 12,000 | 14,900 |
|---|---|---|---|---|
| JMAG over SyR-e, thesis | 0.996 | 0.965 | 0.926 | 0.811 |
| Ours with the stronger magnet | 1.000 | 0.967 | 0.921 | 0.818 |

Why it is likely: the speeds below 6,000 rpm were not fitted, and they agree within 1 %. A stronger magnet costs torque at high speed, because more of the capped current is
spent against it. It is also expected: SyR-e only takes a straight magnet line, while JMAG got the real curve (p. 36 and 61), and the motor was drawn
again in JMAG. With 0.7 to 1.8 times our iron loss the answer stays 1.3 to 2.5 % and stays the best of the four.
What stays open: it is not proven. Thinner bridges in JMAG's drawing would also give more magnet flux. Nothing was changed in the model.
JMAG's bent magnet curve is ruled out as damage: it changes our torque by less than 0.1 %.

## Efficiency of the main motor: 5 of 6 points within 1 point (my pick)

| Speed (rpm) | Torque (Nm) | Thesis, SyR-e | Ours | Ours without the raise |
|---|---|---|---|---|
| 6,411 | 20 | 0.918 | 0.920 | 0.935 |
| 6,411 | 30 | 0.939 | 0.941 | 0.953 |
| 6,411 | 40 | 0.952 | 0.951 | 0.961 |
| 9,623 | 20 | 0.891 | **0.880, miss** | 0.889 |
| 9,623 | 30 | 0.919 | 0.913 | 0.919 |
| 9,623 | 40 | 0.932 | 0.929 | 0.934 |

SyR-e raises the hysteresis loss of the field loops, except the rotor's large ones, by 1 + 0.65 B^2.1 (`mfiles/evalIronLossFEMM.m`, release 3.5 of 7 October 2022). The thesis
does not name its release. Without the raise the first three points are 1 to 2 points too high.

## Efficiency of the NdFeB motor L75: all 6 points within 0.5 points

Solved with the estimated magnet strength of 1.20 T at 89 °C ([how it was estimated](../points-09-10/magnet-temperature.md)).

| Speed (rpm) | Torque (Nm) | Thesis, SyR-e | Ours |
|---|---|---|---|
| 6,411 | 20 | 0.968 | 0.971 |
| 6,411 | 30 | 0.973 | 0.975 |
| 6,411 | 40 | 0.974 | 0.976 |
| 9,623 | 20 | 0.964 | 0.968 |
| 9,623 | 30 | 0.971 | 0.974 |
| 9,623 | 40 | 0.974 | 0.976 |
