# NdFeB benchmark (L75) against the thesis

Status: written before the curve fitting. The torque limit of 5 % is missed with magnets at 20 °C and met at 120 °C, which Noah accepted. Newer
results are in `recheck.md`.

| Quantity | Thesis | MFEM, 20 °C | MFEM, 120 °C | Limit | Result |
|---|---|---|---|---|---|
| Torque at 717 A, 75 mm long | 304 Nm | 328.6 Nm (+8 %) | 309.6 Nm (+2 %) | 5 % | misses at 20 °C, meets at 120 °C |
| Voltage at 5,530 rpm | 400 V | within 5 % | within 5 % | 5 % | meets |
| Peak short-circuit current, 20 °C | 1,710 A | 1,817 A (+6 %) | | 10 % | meets |
| Peak short-circuit current, 120 °C | 1,640 A | | 1,706 A (+4 %) | 10 % | meets |
| Damaged magnet area at 717 A | 0 mm² | | 0 mm² | 0.1 mm² | meets |
| Extra: torque at 572 A, 95 mm long | 310 Nm | 333.9 Nm (+8 %) | 315.8 Nm (+2 %) | none set | same pattern |

The thesis never states the magnet temperature behind its torque. The temperatures of the short-circuit currents are stated.

## What could explain the 8 %

| Possible cause | Change in torque at 20 °C |
|---|---|
| Magnets at 120 °C, not 20 °C | -5.6 % |
| Coils one slot shorter than full pitch (not stated) | -1.9 % |
| Airgap 0.2 mm wider (reading error) | -2.8 % |
| Ribs 0.4 mm wider in all (reading error) | -1.1 % |
| Slots 0.2 mm wider (reading error) | -1.1 % |
| Bridges 0.2 mm thicker (reading error) | -0.7 % |
| Steel that saturates 2 % lower (grade not stated) | -1.5 % |

Added as independent errors, all size readings (magnet size and position too) move the torque by about 3 %. They do not explain 8 % alone.
Torque meets the 5 % limit for magnets above about 68 °C, by a straight line between the two temperatures.
The torque-speed curves in Fig. 4.6 also support warm magnets, see `evidence/points-05-06/average-torque.md`.

## Cost of the curve fitting

About 100 trial curves with 21 rotor positions each, or 2,100 solves. One trial takes about 1 minute on one core, so about 30 minutes on this
machine's 4 cores, plus about 10 minutes for the fast model and the checks. No paid computing.
