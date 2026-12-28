# Physics tests

Waiting means that the test is proven but the simulation code for that step does not exist yet.

## Step 2

| Test | What it proves | Exact answer | Allowed error | Mistakes it must catch | Second method | Source | State |
|---|---|---|---|---|---|---|---|
| inputs.good_file_accepted | A complete, sourced file is accepted and converted to SI units | accepted = 1<br>airgap_m = 0.001<br>magnet_curve_first_H_A_per_m = -2.16e+05 | within 0 absolute<br>within 1e-15 absolute<br>within 1e-06 absolute | refuses everything<br>millimetres kept as metres<br>kA/m kept as A/m | none | definition | waiting |
| inputs.value_without_source | A number with no source is refused | accepted = 0 | within 0 absolute | accepts the bad file | none | rule: no guessed values | waiting |
| inputs.empty_source | An empty source is refused | accepted = 0 | within 0 absolute | accepts the bad file | none | rule: no guessed values | waiting |
| inputs.missing_value | A missing value stops the run and is not filled in | accepted = 0 | within 0 absolute | accepts the bad file | none | rule: no guessed values | waiting |
| inputs.missing_unit | A number with no unit is refused | accepted = 0 | within 0 absolute | accepts the bad file | none | rule: no guessed values | waiting |
| inputs.unknown_unit | A unit the loader does not know is refused | accepted = 0 | within 0 absolute | accepts the bad file | none | rule: no guessed values | waiting |
| inputs.wrong_kind_of_unit | A length given in tesla is refused | accepted = 0 | within 0 absolute | accepts the bad file | none | rule: no guessed values | waiting |
| inputs.not_a_number | Text where a number belongs is refused | accepted = 0 | within 0 absolute | accepts the bad file | none | rule: no guessed values | waiting |
| inputs.negative_length | A negative airgap is refused | accepted = 0 | within 0 absolute | accepts the bad file | none | rule: no guessed values | waiting |
| inputs.unknown_name | A misspelled entry is refused, not ignored | accepted = 0 | within 0 absolute | accepts the bad file | none | rule: no guessed values | waiting |
| inputs.curve_out_of_order | A B-H curve with points out of order is refused | accepted = 0 | within 0 absolute | accepts the bad file | none | rule: no guessed values | waiting |
| inputs.curve_falling | A B-H curve where B falls as H rises is refused | accepted = 0 | within 0 absolute | accepts the bad file | none | rule: no guessed values | waiting |
| inputs.curve_below_vacuum | Steel that magnetizes less than vacuum is refused | accepted = 0 | within 0 absolute | accepts the bad file | none | rule: no guessed values | waiting |
| inputs.curve_single_point | A curve with one point is refused | accepted = 0 | within 0 absolute | accepts the bad file | none | rule: no guessed values | waiting |

## Step 3

| Test | What it proves | Exact answer | Allowed error | Mistakes it must catch | Second method | Source | State |
|---|---|---|---|---|---|---|---|
| mesh.leaf_areas | The drawn pole has the published areas | airgap_area_m2 = 2.582e-05<br>magnet_area_m2 = 0.0002159<br>total_area_m2 = 0.00365 | within 0.001 of the value<br>within 0.001 of the value<br>within 0.001 of the value | diameter used as radius<br>one magnet of each V missing<br>airgap 0.05 mm too wide | agrees | Ayhan 2023, Tables 2 and 4 | waiting |
| mesh.leaf_magnet_mass | Magnet mass agrees with the trade study's motor | magnet_mass_kg = 1.97 | within 0.02 of the value | magnets as long as the 160 mm stack<br>one layer missing | agrees | Brody 2024, Table V, magnet weight | waiting |
| mesh.leaf_sound | No inverted, unnamed or unmatched parts are in the mesh | inverted_elements = 0<br>unnamed_regions = 0<br>unmatched_side_nodes = 0<br>unmatched_gap_nodes = 0<br>slots_in_pole = 6 | within 0 absolute<br>within 0 absolute<br>within 0 absolute<br>within 0 absolute<br>within 0 absolute | one inverted element<br>one unnamed region<br>pole sides do not line up<br>rotor and stator nodes do not line up<br>wrong number of slots | none | definition | waiting |
| mesh.gap_nodes_even | Airgap nodes are evenly spaced, so the rotor can turn node by node | largest_spacing_error = 0 | within 1e-09 absolute | uneven spacing | none | definition | waiting |

## Step 4

| Test | What it proves | Exact answer | Allowed error | Mistakes it must catch | Second method | Source | State |
|---|---|---|---|---|---|---|---|
| field.round_wire | Field, potential and energy of a wire in air | B_inside_T = 0.002<br>B_outside_T = 0.001<br>A_centre_Wb_per_m = 5.605e-05<br>energy_J_per_m = 0.002553 | within 0.005 of the value<br>within 0.001 of the value<br>within 0.001 of the value<br>within 0.001 of the value | RMS current used as peak<br>permeability 1 % high<br>energy without the half<br>current direction reversed | agrees | closed form | waiting |
| field.permeable_ring | Fields jump correctly between air and steel of constant permeability | B_ring_T = 0.8<br>B_beyond_ring_T = 0.0005 | within 0.002 of the value<br>within 0.002 of the value | steel treated as air<br>ring shields the field outside | agrees | closed form | waiting |
| field.steel_cylinder_in_field | A steel cylinder gathers an applied field by the right amount | B_inside_T = 0.9441 | within 0.001 of the value | cylinder ignored<br>outer boundary treated as infinitely far | agrees | closed form | waiting |
| field.magnet_cylinder | A magnet in air has the right field and self-demagnetizing field | B_inside_T = 0.4563<br>H_inside_A_per_m = -3.933e+05 | within 0.001 of the value<br>within 0.001 of the value | magnetization reversed<br>remanence used as magnetization in A/m<br>recoil permeability ignored | agrees | closed form | waiting |
| field.bent_magnet_cylinder | A magnet past the bend in its curve settles at the right point | B_inside_T = 0.1827<br>H_inside_A_per_m = -2.008e+05 | within 0.002 of the value<br>within 0.002 of the value | bend ignored, straight line extended | agrees | closed form | waiting |
| field.saturating_ring_gently | Steel follows its B-H curve when driven gently | B_inner_T = 0.6866<br>B_outer_T = 0.5206<br>flux_Wb_per_m = 0.005986 | within 0.003 of the value<br>within 0.003 of the value<br>within 0.001 of the value | saturation ignored<br>units of H off by 1000 | agrees | closed form | waiting |
| field.saturating_ring_to_the_knee | Steel follows its B-H curve when driven to the knee | B_inner_T = 1.92<br>B_outer_T = 1.886<br>flux_Wb_per_m = 0.01903 | within 0.003 of the value<br>within 0.003 of the value<br>within 0.001 of the value | saturation ignored<br>units of H off by 1000 | agrees | closed form | waiting |
| field.saturating_ring_deep_into_saturation | Steel follows its B-H curve when driven deep into saturation | B_inner_T = 2.188<br>B_outer_T = 2.135<br>flux_Wb_per_m = 0.0216 | within 0.003 of the value<br>within 0.003 of the value<br>within 0.001 of the value | saturation ignored<br>units of H off by 1000 | agrees | closed form | waiting |
| field.ring_magnet_before_the_bend | A ring magnet opposed by current sits before the bend | B_inner_T = 0.8952<br>B_outer_T = 0.9241 | within 0.002 of the value<br>within 0.002 of the value | opposing current treated as helping | none | closed form | waiting |
| field.ring_magnet_past_the_bend | A ring magnet opposed by current sits past the bend | B_inner_T = 0.5009<br>B_outer_T = 0.8255 | within 0.002 of the value<br>within 0.002 of the value | opposing current treated as helping<br>bend ignored | none | closed form | waiting |
| field.steel_derivative_low | Automatic differentiation gives the exact slope of the steel curve at 0.5 T | dHx_dBx = 233<br>dHy_dBy = 209.8<br>dHx_dBy = 0 | within 1e-08 of the value<br>within 1e-08 of the value<br>within 2.1e-06 absolute | slope of the curve left out<br>slope added in both directions | agrees | closed form | waiting |
| field.steel_derivative_knee | Automatic differentiation gives the exact slope of the steel curve at 1.6 T | dHx_dBx = 2069<br>dHy_dBy = 486.1<br>dHx_dBy = 0 | within 1e-08 of the value<br>within 1e-08 of the value<br>within 4.86e-06 absolute | slope of the curve left out<br>slope added in both directions | agrees | closed form | waiting |
| field.steel_derivative_saturated | Automatic differentiation gives the exact slope of the steel curve at 2.2 T | dHx_dBx = 7.879e+05<br>dHy_dBy = 7.307e+04<br>dHx_dBy = 0 | within 1e-08 of the value<br>within 1e-08 of the value<br>within 0.000731 absolute | slope of the curve left out<br>slope added in both directions | agrees | closed form | waiting |
| field.no_source_no_field | With no current and no magnet, nothing appears | B_max_T = 0 | within 1e-14 absolute | leftover field | none | physical law | waiting |
| field.flux_conserved | Flux entering any closed loop leaves it | worst_net_flux_share = 0 | within 1e-10 absolute | 0.1 % of flux lost | none | physical law | waiting |
| field.current_law | H around a closed loop equals the current inside it | worst_current_error_share = 0 | within 0.01 absolute | one slot has the wrong turns | none | physical law | waiting |
| field.sources_add_up | In linear materials, magnet field plus current field equals both together | largest_difference_share = 0 | within 1e-09 absolute | magnet counted twice | none | physical law | waiting |
| field.reversing_sources_reverses_field | Reversing magnets and currents reverses the field, even in saturated steel | largest_difference_share = 0 | within 1e-08 absolute | B-H curve not symmetric | none | physical law | waiting |
| field.finer_mesh_same_answer | Halving the mesh size does not change the airgap field | airgap_B_change_share = 0 | within 0.005 absolute | mesh too coarse | none | numerical requirement, my limit | waiting |
| field.converges_at_0x_peak_current | The solver settles at 0 times the 480 A peak current | converged = 1<br>steps_over_25 = 0<br>energy_balance_error_share = 0 | within 0 absolute<br>within 0 absolute<br>within 1e-06 absolute | gave up but still reported a field<br>crawling<br>stopped early | none | numerical requirement, my limit | waiting |
| field.converges_at_1x_peak_current | The solver settles at 1 times the 480 A peak current | converged = 1<br>steps_over_25 = 0<br>energy_balance_error_share = 0 | within 0 absolute<br>within 0 absolute<br>within 1e-06 absolute | gave up but still reported a field<br>crawling<br>stopped early | none | numerical requirement, my limit | waiting |
| field.converges_at_3x_peak_current | The solver settles at 3 times the 480 A peak current | converged = 1<br>steps_over_25 = 0<br>energy_balance_error_share = 0 | within 0 absolute<br>within 0 absolute<br>within 1e-06 absolute | gave up but still reported a field<br>crawling<br>stopped early | none | numerical requirement, my limit | waiting |
| field.newton_speeds_up | Error falls quadratically near the answer, as it must with a correct derivative | newton_order = 2 | within 0.3 absolute | derivative wrong, only linear speed | none | Newton's method theory | waiting |

## Step 5

| Test | What it proves | Exact answer | Allowed error | Mistakes it must catch | Second method | Source | State |
|---|---|---|---|---|---|---|---|
| torque.current_sheets_30_degrees | Torque has the exact size and direction at 30 electrical degrees | torque_Nm_per_m = 1122 | within 0.005 of the value | sign wrong<br>one pole reported as the whole motor<br>mechanical and electrical angle mixed<br>2 % high | agrees | closed form | waiting |
| torque.current_sheets_90_degrees | Torque has the exact size and direction at 90 electrical degrees | torque_Nm_per_m = 2244 | within 0.005 of the value | sign wrong<br>one pole reported as the whole motor<br>mechanical and electrical angle mixed<br>2 % high | agrees | closed form | waiting |
| torque.current_sheets_200_degrees | Torque has the exact size and direction at 200 electrical degrees | torque_Nm_per_m = -767.5 | within 0.005 of the value | sign wrong<br>one pole reported as the whole motor<br>mechanical and electrical angle mixed<br>2 % high | agrees | closed form | waiting |
| torque.two_methods_agree | Stress torque and energy torque agree on the Leaf | difference_share = 0 | within 0.01 absolute | visible error | none | physical law; the limit is my pick | waiting |
| torque.same_at_any_radius | Torque does not depend on where in the airgap it is measured | difference_share = 0 | within 0.01 absolute | visible error | none | physical law; the limit is my pick | waiting |
| torque.action_equals_reaction | Stator torque is equal and opposite to rotor torque | difference_share = 0 | within 1e-06 absolute | visible error | none | physical law; the limit is my pick | waiting |
| torque.one_pole_equals_two | One pole with sign-flipping sides gives the same answer as two poles | difference_share = 0 | within 1e-06 absolute | visible error | none | physical law; the limit is my pick | waiting |
| torque.repeats_every_pole | Turning one full pole flips the field and leaves torque unchanged | difference_share = 0 | within 1e-06 absolute | visible error | none | physical law; the limit is my pick | waiting |
| torque.rotation_adds_no_error | A smooth magnet rotor feels no torque at any angle | difference_share = 0 | within 1e-06 absolute | visible error | none | physical law; the limit is my pick | waiting |
| winding.dq_round_trip | Phase currents and rotor-frame currents convert both ways without loss | i_a_A = -256.7<br>i_b_A = 359.1<br>i_c_A = -102.5<br>d_back_A = -120<br>q_back_A = 350 | within 1e-09 absolute<br>within 1e-09 absolute<br>within 1e-09 absolute<br>within 1e-09 absolute<br>within 1e-09 absolute | d and q swapped<br>power-invariant scaling mixed in | agrees | closed form | waiting |
| winding.torque_formula | Rotor-frame torque keeps the 3/2 factor and the reluctance term | torque_Nm = 247.8 | within 1e-12 of the value | 3/2 left out<br>reluctance torque left out<br>poles used as pole pairs | agrees | closed form | waiting |
| winding.currents_cancel | Phase currents always sum to zero, and slot currents match the winding | phase_sum_A = 0<br>slots_with_wrong_phase = 0<br>winding_factor = 0.9659 | within 1e-09 absolute<br>within 0 absolute<br>within 1e-06 of the value | two slots swapped<br>one phase reversed<br>short-pitched coils assumed | agrees | 48 slots, 8 poles, single layer, two slots per pole per phase; Ayhan 2023, Table 3 | waiting |
| winding.published_loading | The Leaf winding gives the published electric loading and current density | electric_loading_A_per_m = 1.179e+05<br>current_density_A_per_mm2 = 16.88 | within 0.005 of the value<br>within 0.005 of the value | 4 parallel paths<br>480 A taken as RMS | agrees | Brody 2024, Table V; winding from Ayhan 2023, Table 3 | waiting |
| inductance.round_wire | Inductance includes the field inside the conductor | L_H_per_m = 5.105e-07 | within 0.001 of the value | inside of the wire ignored<br>energy factor missed | agrees | closed form | waiting |
| inductance.saturated_ring | Apparent and incremental inductance differ correctly in saturated steel | apparent_H_per_m = 9.954e-06<br>incremental_H_per_m = 2.077e-07 | within 0.002 of the value<br>within 0.005 of the value | one used for the other<br>unsaturated value used | agrees | closed form | waiting |
| inductance.symmetric | Phase A acts on B exactly as B acts on A, even in saturated steel | difference_share = 0 | within 0.0001 absolute | visible error | none | physical law; the limit is my pick | waiting |
| inductance.derivative_matches_difference | Automatic differentiation agrees with two nearby solves | difference_share = 0 | within 0.0001 absolute | visible error | none | physical law; the limit is my pick | waiting |
| inductance.energy_matches_linkage | Magnet-free energy equals half of current times flux linkage in linear steel | difference_share = 0 | within 0.0001 absolute | visible error | none | physical law; the limit is my pick | waiting |

## Step 6

| Test | What it proves | Exact answer | Allowed error | Mistakes it must catch | Second method | Source | State |
|---|---|---|---|---|---|---|---|
| demagnetization.mild_field_no_loss | A field that stays before the bend leaves no damage | remanence_left_T = 1<br>B_final_T = 1 | within 0.002 of the value<br>within 0.002 of the value | damage reported where there is none | agrees | recoil line, by hand | waiting |
| demagnetization.strong_field_then_off | After a field past the bend, the magnet returns weaker | remanence_left_T = 0.5809<br>B_final_T = 0.5809 | within 0.002 of the value<br>within 0.002 of the value | no memory, damage forgotten<br>magnet lost completely past the bend | agrees | recoil line, by hand | waiting |
| demagnetization.strong_then_mild | A later mild field does not hide or add to the damage | remanence_left_T = 0.5809<br>B_final_T = 0.4552 | within 0.002 of the value<br>within 0.002 of the value | no memory, damage forgotten<br>magnet lost completely past the bend | agrees | recoil line, by hand | waiting |
| demagnetization.mild_then_strong | The order of a mild and a strong field does not matter | remanence_left_T = 0.5809<br>B_final_T = 0.4552 | within 0.002 of the value<br>within 0.002 of the value | no memory, damage forgotten<br>magnet lost completely past the bend | agrees | recoil line, by hand | waiting |
| demagnetization.repeated_strong_field | Repeating the same field does no further damage | remanence_left_T = 0.5809<br>B_final_T = 0.5809 | within 0.002 of the value<br>within 0.002 of the value | no memory, damage forgotten<br>magnet lost completely past the bend | agrees | recoil line, by hand | waiting |
| demagnetization.worse_field_adds_damage | A stronger second field does add damage | remanence_left_T = 0.5004<br>B_final_T = 0.5004 | within 0.002 of the value<br>within 0.002 of the value | no memory, damage forgotten<br>magnet lost completely past the bend | agrees | recoil line, by hand | waiting |
| demagnetization.helping_field_does_not_heal | A helping field does not restore the magnet | remanence_left_T = 0.5809<br>B_final_T = 0.5809 | within 0.002 of the value<br>within 0.002 of the value | no memory, damage forgotten<br>magnet lost completely past the bend | agrees | recoil line, by hand | waiting |
| demagnetization.damaged_share | The damaged share of the magnet is measured by area, as the trade study defines it | damaged_share = 0.3911 | within 0.01 absolute | measured by radius instead of area<br>whole magnet counted if any part is damaged<br>damage forgotten | agrees | closed form | waiting |
| demagnetization.field_across_magnet_ignored | Only the field against the magnetization causes damage, and a rotated magnet gives the same answer | difference_share = 0 | within 0.001 absolute | global axes used | none | symmetry | waiting |
| demagnetization.leaf_magnet_safe | The commercial NdFeB motor shows no damage at its rated test | damaged_share = 0 | within 0.001 absolute | coercivity in the wrong units | none | N30UH curve is straight past zero B at 300 K (Brody 2024, Fig. 1) | waiting |

## Step 7

| Test | What it proves | Exact answer | Allowed error | Mistakes it must catch | Second method | Source | State |
|---|---|---|---|---|---|---|---|
| published.leaf | The NdFeB Leaf motor is reproduced. This is the main gate | rated_torque_Nm = 152.2<br>peak_torque_Nm = 272.3<br>rated_airgap_B_T = 0.897<br>peak_airgap_B_T = 1.004<br>Ld_mH = 0.214<br>Lq_mH = 0.607<br>short_circuit_current_A = 409.6<br>torque_ripple_percent = 6.45 | within 0.05 of the value<br>within 0.05 of the value<br>within 0.1 of the value<br>within 0.1 of the value<br>within 0.1 of the value<br>within 0.1 of the value<br>within 0.1 of the value<br>within 3 absolute | RMS current used as peak<br>cold magnets<br>wrong number of parallel paths | none | Brody 2024, Table V, 100 degC magnets | waiting |

## Step 8

| Test | What it proves | Exact answer | Allowed error | Mistakes it must catch | Second method | Source | State |
|---|---|---|---|---|---|---|---|
| published.direct_swap | Weaker magnets in the unchanged Leaf lower torque as published | MnBi_peak_torque_Nm = 200<br>ferrite_peak_torque_Nm = 165 | within 0.08 of the value<br>within 0.08 of the value | magnet not actually changed | none | Brody 2024, Section II | waiting |
| published.mnbi_design_1 | MnBi design 1 is reproduced, using dimensions scaled from a drawing | rated_torque_Nm = 158.1<br>peak_torque_Nm = 287.4<br>demagnetization_limit_C = 10 | within 0.1 of the value<br>within 0.1 of the value<br>within 15 absolute | Leaf length kept<br>coercivity assumed to fall with heat | none | Brody 2024, Table V, 100 degC magnets and Fig. 10 | waiting |

## Step 9

| Test | What it proves | Exact answer | Allowed error | Mistakes it must catch | Second method | Source | State |
|---|---|---|---|---|---|---|---|
| design.torque_scales_with_length | Doubling the stack length doubles torque in the 2D model | torque_ratio = 2 | within 1e-09 of the value | length ignored | none | 2D model definition | waiting |
| design.thicker_magnet_is_safer | Thicker magnets never show more damage at the same current | steps_where_damage_rose = 0 | within 0 absolute | one wrong step | none | physical trend; a failure needs explaining, not hiding | waiting |
| design.current_cap_holds | No operating point uses more opposing current than the cap | points_above_cap = 0<br>points_above_480_A = 0 | within 0 absolute<br>within 0 absolute | cap ignored at high speed<br>total current ignored | none | Noah's decision on the controller; Brody 2024 current limit | waiting |
| design.sensitivities | Torque sensitivity to magnet strength agrees with two nearby solves | difference_share = 0 | within 0.001 absolute | magnet term left out of the derivative | none | definition of a derivative | waiting |

## Step 10

| Test | What it proves | Exact answer | Allowed error | Mistakes it must catch | Second method | Source | State |
|---|---|---|---|---|---|---|---|
| stress.spinning_ring | Stress in a spinning ring at 12,000 rpm | largest_stress_Pa = 4.383e+07 | within 0.01 of the value | rpm used as rad/s<br>diameter used as radius<br>10,000 rpm used | agrees | closed form | waiting |
| stress.spinning_solid | Stress in a spinning solid at 12,000 rpm | largest_stress_Pa = 2.138e+07 | within 0.01 of the value | rpm used as rad/s<br>diameter used as radius<br>10,000 rpm used | agrees | closed form | waiting |
| heat.slab | Temperature rise in a slab that makes its own heat | hottest_rise_K = 0.5556 | within 0.001 of the value | full thickness used<br>half left out | agrees | closed form | waiting |
| loss.eddy_in_sheet | Eddy current loss in a thin sheet, the basis for steel and magnet loss | loss_W_per_m3 = 2.665e+04 | within 0.01 of the value | RMS field used as peak<br>rad/s used as Hz<br>mechanical frequency used | agrees | closed form | waiting |
| loss.copper | Copper loss uses RMS current in all three phases | loss_W = 2139 | within 1e-09 of the value | peak current used<br>one phase only | agrees | closed form | waiting |
