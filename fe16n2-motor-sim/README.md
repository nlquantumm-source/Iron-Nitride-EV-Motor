# Fe16N2 motor simulation

2D magnetic model, built on MFEM, of the interior permanent magnet motors in one thesis: L'Abbate, Politecnico di Torino, 2022/23.
Its goal is to infer the thesis's unpublished iron nitride magnet curve from the motor results that it does publish.

The work follows 13 points: (1, 2) system and boundary conditions, (3, 4) governing and constitutive laws, (5, 6) transforms and
non-dimensional form, (7, 8) closed-form model, (9, 10) calibration, (11, 12) other physics and limits, (13) verify and validate.
Every even point verifies the one before it, and Noah approves each pair before the next starts.
After point 13 comes one more stage on the same motor, with no redesign: how much remanence and coercivity the iron nitride magnet
needs, backed by short-circuit survival and the torque lost after demagnetization, including repeated events.
Points 1 to 10 are built, and `verify` judges them. Points 11 and 12 are built, with one efficiency point outside its limit, see
`evidence/points-11-12/README.md`. All 12 were rechecked in `evidence/v-and-v/README.md`. From here the work follows stages 0 to 7; stage 0 is in
`evidence/stage-0/`. Until points 11 and 12 are accepted, `verify` shows those tests as waiting until `built_through_point` is raised to 12.

## Use it

```
sudo ./setup.sh    # once per machine: compiles MFEM, installs Gmsh (about 7 minutes on 4 cores)
./verify           # builds this code and runs every check (about 30 minutes on 4 cores)
```

`verify` exits with 0 only when every check passes.

## How it is laid out

- `data/system.json`: every size, material, current and boundary condition, each with its source and origin.
- `data/measure_thesis.py`, `data/pocket.py`, `data/draw_motors.py`: how sizes were read from the thesis pictures, the pocket shape, and the drawing.
- `motor_sim.py`, `sim/`: the simulation program. It answers one problem at a time, as JSON.
- `sim/mesh.py`: draws and meshes one pole. The rotor and stator meet on evenly spaced nodes in the airgap, so the rotor can turn.
- `solver/`: the MFEM field solver. It solves Ampère's law by Newton's method on curved (second-order) triangles. The slopes of the steel
  and magnet curves come from automatic differentiation. Each magnet point keeps the worst field it has seen and returns on a recoil line.
- `sim/frames.py`: phase and rotor-frame (d, q) quantities, the winding, the torque formula and the voltage.
- `sim/scaling.py`: the non-dimensional form. Lengths in rotor radii and flux density in steel saturation leave Ampère's law without constants.
- `sim/field.py`, `sim/motor.py`, `sim/examples.py`: put materials and currents on a mesh and run the solver, for the motors and for the
  problems with exact answers.
- `sim/reduced.py`: the closed-form model. The thesis's design equations, and one pole as a small magnetic circuit that solves in milliseconds.
- `sim/operation.py`: best current angle, torque, voltage, worst short-circuit current and magnet damage of a motor.
- `sim/calibration.py`: infers the iron nitride curve and writes `data/inferred_magnet.json` (`python -m sim.calibration`, 2 minutes, plus 4 the first time).
- `sim/limits.py`: the most torque at each speed, compared with the thesis's whole torque curve (`evidence/points-05-06/average-torque.md`).
- `sim/temperature.py`: how warm the NdFeB magnets were (`python -m sim.temperature`). Writes `data/magnet_temperature.json` from the stored
  solves in `data/benchmark_responses.json`. New solves take about 35 minutes.
- `sim/plate.py`, `solver/plate_solver.cpp`, `sim/solids.py`: stress in the spinning rotor and heat flow, both solved in MFEM.
- `sim/losses.py`: iron loss from the solved field as SyR-e counts it, copper loss with alternating current, and efficiency.
- `sim/ripple.py`: torque ripple, a comparison with the thesis that was never fitted.
- `sim/fast.py`: the closed-form model corrected with field solves, and how torque answers to magnet strength.
- `tests/`: the physics tests, one file per verification point. `built_through_point` in `checks.toml` says how far they run.
- `versions.env`: the exact MFEM commit and Gmsh version.
- `checks/checks.toml`: every check, its limit and the reason for the limit.
- `checks/<part>/`: the code behind each check.
- `evidence/`: the check results sent for approval after each pair of points.

## Rules

1. Every number a check prints must have a limit in `checks.toml`. A number without a limit fails.
2. Every check carries at least one deliberate mistake that it must catch, except a plain version check.
3. When a mistake is found, it becomes a new check before the fix.
4. No input value is guessed. A value without a source is refused.
5. Compiler warnings stop the build.

## Slips in the thesis, and what the file uses

- Torque equations (4) and (8) are printed with 2/3. The file's tests use 3/2, which follows from the current convention.
- Table 4.1 prints a 230 mm stator. The drawing prints 235.0 mm, and only that fits the stated iron mass.
- Page 28 prints 16 turns for the 6-pin motor and 24 for the 8-pin one. Pins, slots and paths give the reverse, so L75 has 24.
- Page 58 states demagnetization figures that disagree with Table 5.3. Neither is used; Table 7.1 is.

## Open items

- Not stated anywhere: coil pitch (full pitch chosen), magnet temperature (estimated at 89 °C, 54 to 127 °C, see
  `evidence/points-09-10/magnet-temperature.md`), the current angle, the exact NO27 grade, pin height and insulation, cooling.
- Bridges between pockets and rotor surface are measured, about 0.8 to 1.2 mm with 0.15 mm uncertainty. They leak magnet flux, so the inferred remanence carries 0.02 T of doubt.
- The inner pocket of case 1713 first had an outline that crossed itself. It was measured again, and `verify` now refuses such an outline.
- The benchmark's torque is 8 % above the thesis with magnets at 20 °C, outside the 5 % limit, and 2 % above at 120 °C. The thesis does not
  state the temperature. See `evidence/points-09-10/benchmark.md` for the other possible causes.
- The inferred iron nitride curve has a remanence of 1.50 T (1.45 to 1.70) and a knee at -191 kA/m (-181 to -228). No result fixes its recoil
  permeability. An earlier fit to one torque value gave 1.38 T and was wrong. See `evidence/points-09-10/recheck.md`.
- JMAG's printed peak voltages include slot harmonics and depend on a time step that the thesis does not state.
- Rotor and stator both own a node where the pole sides meet the airgap. They were once tied to each other by mistake, which only shows
  when the rotor turns. The solver now refuses a node with two partners.
- A motor's airgap field changes by up to 0.12 % on a mesh with half-size triangles.
- The closed-form model agrees with the field solver within 0.3 % on inductance when the steel cannot saturate, 2.4 % on no-load flux and
  3 % on torque at 717 A and 45°. With saturated steel its q-axis flux is 15 to 30 % too high, and its torque is 9 % too high at 60°
  and 27 % at 75°. Use it for trends and first estimates only. Torque, voltage and demagnetization limits are judged with the field solver.
- Two parts of the circuit, the narrowing teeth and the neck beside the inner pocket, were added after the first comparison with the
  field solver. Their sizes come from the drawing. No number was fitted.
- Calculated iron mass is 3 % below the thesis for all three iron nitride motors. The cause is not known.
