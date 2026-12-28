# Check results

## PASS: toolchain.mfem_version

The solver library is the exact version the plan names.

| Measured | Value | Limit | Why this limit | Result |
|---|---|---|---|---|
| mfem_version | 4.10.1 | = 4.10.1 | Version named in the approved plan | pass |
| mfem_commit | 4cd8e52a89d91f0c869521fe97d214309cd181c1 | = 4cd8e52a89d91f0c869521fe97d214309cd181c1 | Commit named in the approved plan (4cd8e52) | pass |

## PASS: toolchain.field_solve

MFEM and the direct solver give the known answer to a field problem.

| Measured | Value | Limit | Why this limit | Result |
|---|---|---|---|---|
| order1_convergence_rate | 1.994 | 1.9 to 2.1 | Theory: error falls by 2^2 when the mesh is halved | pass |
| order2_convergence_rate | 2.999 | 2.9 to 3.1 | Theory: error falls by 2^3 when the mesh is halved | pass |
| order1_relative_residual | 1.273e-14 | at most 1e-12 | A direct solver should reach round-off | pass |
| order2_relative_residual | 1.114e-13 | at most 1e-12 | A direct solver should reach round-off | pass |
| order2_l2_error | 8.601e-06 | at most 0.0001 | My pick: far below the 1 % accuracy the motor needs | pass |

| Deliberate mistake | Noticed by | Result |
|---|---|---|
| source_1_percent_high | order1_convergence_rate, order2_convergence_rate, order2_l2_error | caught |

## PASS: toolchain.mesh_import

Curved Gmsh shapes and region names reach MFEM intact.

| Measured | Value | Limit | Why this limit | Result |
|---|---|---|---|---|
| gmsh_version | 5.0.0 | = 5.0.0 | Version pinned in versions.env | pass |
| magnet_area_relative_error | 4.633e-07 | at most 0.0001 | My pick: 100 times tighter than the motor needs | pass |
| air_area_relative_error | 1.159e-07 | at most 0.0001 | My pick: 100 times tighter than the motor needs | pass |

| Deliberate mistake | Noticed by | Result |
|---|---|---|
| magnet_1_percent_large | air_area_relative_error, magnet_area_relative_error | caught |
| regions_swapped | air_area_relative_error, magnet_area_relative_error | caught |

## PASS: harness.notices_misbehaviour

The checker itself fails a wrong, missing, extra, broken, crashed or stuck result.

| Measured | Value | Limit | Why this limit | Result |
|---|---|---|---|---|
| answer | 42 | = 42 | Fixed by the stub | pass |

| Deliberate mistake | Noticed by | Result |
|---|---|---|
| wrong | answer | caught |
| nan | answer | caught |
| silent | answer | caught |
| unjudged | surprise | caught |
| crash | exit | caught |
| hang | answer, exit | caught |

## PASS: suite.rejects_weak_tests

A physics test that could not notice a mistake is rejected.

| Measured | Value | Limit | Why this limit | Result |
|---|---|---|---|---|
| weak_tests_missed | 0 | = 0 | Six weak tests are supplied and all must be rejected | pass |
| sound_test_rejected | 0 | = 0 | The sound one must be kept | pass |

| Deliberate mistake | Noticed by | Result |
|---|---|---|
| one_weak_test_made_sound | weak_tests_missed | caught |

## PASS: suite.right_answers_pass

Every physics test accepts the right answers through the real question-and-answer path.

| Measured | Value | Limit | Why this limit | Result |
|---|---|---|---|---|
| right_answers_rejected | 0 | = 0 | Added after a trial run showed that four mesh tests rejected right answers | pass |

| Deliberate mistake | Noticed by | Result |
|---|---|---|
| answers_10_percent_high | right_answers_rejected | caught |
