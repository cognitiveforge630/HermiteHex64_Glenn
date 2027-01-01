# Chronological bug register

BUG-001 through BUG-048 were recorded on 2026-12-27. Later entries identify the reviewed revision and the extent of verification.

## Final audit on 2026-12-29

The [final audit and critical-defect matrix](FINAL_AUDIT.md) record the present local status, regression evidence and completed D1-YZ production replay. Historical status descriptions below remain as recorded at their respective review dates; they are not the latest release status.

## Local follow-up on 2026-12-29

Base [ba9d1fc](https://github.com/cognitiveforge630/HermiteHex64_Glenn/commit/ba9d1fc38d4e67ef6226f483cf424a04621039fc). BUG-050, BUG-051 and BUG-053 through BUG-059 are **patched locally; final regression suite and production replay completed**. BUG-014 remains unchanged. The December 28 descriptions below preserve the original reproductions.

| Findings | Implementation and checks |
|---|---|
| 050, 051 | Checkpoint replacement invalidates both shear images. The viewer checks the ordered archive digest and D1 fingerprint before rendering. |
| 053 | Component and resultant Bernstein bounds propagate through volume weighting, eligibility and the 2% decision. Ambiguous or contradictory estimates require RECHECK. |
| 054, 055 | Missing required checkpoints retire the live study on finalization and refresh. Combined decisions reject an absent or unknown common status. |
| 056, 058 | Scheduled and Gauss material peaks retain each density, cell side and position. Near-limit comparisons use rational stresses and squared resultant limits. |
| 057 | Full pair replay reconstructs supplemental eligibility, failures, maxima, statuses and YZ reversals from reference stresses. |
| 059 | Both pairs use all three fields at 512 D3 Gauss points per beam cell. Separate packed evidence supports replay and failure location. |

[Focused tests](../redwood_1500/test_followup.py) include both BUG-059 examples and controls. [Replay mutation test](../redwood_1500/test_repairs.py) and [study tests](../redwood_1500/test_hex64.py) remain part of the longer run. See [local verification](../README.md#local-verification). No production replay or revised stress values accompany these edits.

## D1-YZ release review on 2026-12-28

Reviewed [main at b66ffc6](https://github.com/cognitiveforge630/HermiteHex64_Glenn/tree/b66ffc6b77a1066ab44f55c896aab16794d2fb54). **Patched** entries are BUG-049 and BUG-052. Initially unpatched entries were BUG-050, BUG-051 and BUG-053 through BUG-056. The [averaging counterexample](#bug-053-averaging-can-report-a-3-percent-change-within-tolerance) affects interpretation of the supplemental heatmaps. The recorded pointwise study remains FAIL. No production solve or full replay was run in this review.

## Supplemental shear review on 2026-12-28

BUG-057 and BUG-058 were initially unpatched. Both tests used synthetic Hermite fields on nested unit cubes with 1, 8 and 64 cells, Python execution without Numba acceleration, and synthetic checkpoint loading and stamps. Neither test establishes an error in the published D3 stresses or changes the recorded study FAIL.

## Redwood follow-up on 2026-12-28

**Patched in Redwood** identifies the implementation changes in this revision. Historical reproductions below describe the earlier code. These entries remain subject to production verification. The tests used synthetic fields and fresh tagged meshes. No archived production fields were replayed and no published stresses were revised.

| Findings | Changes and regression coverage |
|---|---|
| 015–018, 021, 027–029, 035 | [Comparison](../redwood_1500/compare.py), [finalization](../redwood_1500/shear_average.py) and [viewer](../redwood_1500/view_qoi.py) check coverage, exact boundary decisions, status, packed evidence and failure flags. Both registered 2% reversals are regression cases. |
| 019–020, 036–037, 045, 047 | [Publication](../study_checks.py) serializes writers and rolls back failed replacements. [Checkpoint creation](../redwood_1500/solve.py) checks axes and rereads the mesh. Standalone comparisons write separate diagnostics. Tests inject a competing writer, a replacement failure and identity changes. |
| 022–023, 048 | [Pair replay](../redwood_1500/audit_round5.py) checks material peaks and readings at reported maxima. [Full replay](../redwood_1500/audit_round6.py) records verification separately. Tests tamper with evidence and exercise success, failure and interruption. |
| 024–026, 038 | Redwood package imports, output defaults and [mesh selection](../redwood_1500/mesh.py) agree across the solver and viewers. Direct and module launches were checked on Linux. Windows PowerShell execution remains untested. |
| 030–031, 040–041, 046 | [Operator](../redwood_1500/hex64.py) checks input shape, domain and storage. [PSI maps](../redwood_1500/view_psi.py) include all 1,387 samples. Tests compare force vectors with Numba enabled and reproduce the mixed-derivative peak. Other solver variants still require separate review. |
| 034, 042 | [Supplemental shear diagnostics](../redwood_1500/compare.py) report direction reversals and signed YZ, absolute XZ and resultant changes. These independent indicators leave the original acceptance criteria unchanged. |

See [follow-up tests](../redwood_1500/test_repairs.py) and [Redwood tests](../redwood_1500/test_hex64.py). The [five remaining regression cases](../redwood_1500/test_coverage.py) use small models. All follow-ups selected for repair now have Redwood patches. The final production replay is VERIFIED / FAIL; see [final audit](FINAL_AUDIT.md).

### Additional checks before production verification

| Finding | Implementation and small-model result |
|---|---|
| 032 | [Residual checks](../study_checks.py) retain the Euclidean test and add a provisional 1e-8 preconditioned relative limit on save and load. The 10,140-unknown Numba model rejected both perturbed fields. Corner stresses agreed within 1e-5 psi at PCG targets 1e-10 and 1e-12. D1–D3 calibration remains open. This check cannot guarantee pointwise accuracy. |
| 033 | [Interior search](../redwood_1500/coverage_checks.py) adds 512 Gauss locations per fine cell and refines around the strongest observed peaks. The example reached approximately 162.463 psi and exceeded 2%. Finite sampling cannot certify a continuous maximum. |
| 039 | [Shear integration](../redwood_1500/integration.py) compares orders six and eight and subdivides sign-changing cells using Bernstein bounds. The two polynomial examples agreed with their exact means to 0.0001 psi on each mesh. Unresolved estimates carry flags and are excluded from diagnostic percentage comparisons. |
| 043–044 | [Common D3 screen](../redwood_1500/coverage_checks.py) detects the 100% drop and the 3.473904% change at locations shared by all three evaluations. The original pairwise results remain available. A combined PASS also requires the common screen and interior checks to pass. |

## Register

| ID | Round | Severity | Defect and consequence | Corrective action | Verification status |
|---|---|---|---|---|---|
| BUG-001 | 1 | Critical | `redwood_1500/shear_average.py`: a 10% pointwise shear failure could still produce a three-density PASS. | Separate averaging diagnostics from strict acceptance. | Patched (reported); Round 4/5 pointwise replay passed without needing averaging; targeted negative-case rerun not supplied here. |
| BUG-002 | 1 | Critical | `redwood_1500/compare.py`: duplicate/substituted samples escaped coverage validation. | Strengthen independent sample and component coverage checks. | Patched (reported); original independent operator check covered eight refinement patterns and 1,387 positions; post-patch mutation evidence not supplied. |
| BUG-003 | 1 | Critical | `solve.py`, `shear_average.py`: checkpoint replacement left stale study/pair reports and images. | Invalidate dependent evidence and bind reports to current checkpoints. | Patched (reported); replacement regression not supplied. |
| BUG-004 | 2 | Critical | Load mislabeling could associate results with an incorrect load case. | Validate load identity and provenance. | Patched (reported); Round 2 aggregate checks passed. |
| BUG-005 | 2 | Critical | Incomplete or contradictory evidence could produce PASS. | Reject incomplete/inconsistent acceptance evidence. | Patched (reported); Round 2 aggregate checks passed. |
| BUG-006 | 2 | Critical | Stress component verification was incomplete. | Require component verification in acceptance. | Patched (reported); Round 2 aggregate checks passed. |
| BUG-007 | 2 | Critical | Invalid checkpoint dtypes could be accepted. | Validate checkpoint array dtypes. | Patched (reported); Round 2 aggregate checks passed. |
| BUG-008 | 3 | Critical | Threshold precision could alter decisions near limits. | Harden threshold comparisons. | Patched (reported); five targeted tests passed for round. |
| BUG-009 | 3 | Critical | Material dictionary ordering affected handling. | Make material interpretation independent of dictionary order. | Patched (reported); five targeted tests passed for round. |
| BUG-010 | 3 | Critical | Failed reruns could delete existing evidence. | Preserve valid evidence on failed reruns. | Patched (reported); five targeted tests passed for round. |
| BUG-011 | 4 | Critical | Rigid-body translation could change convergence decisions. | Enforce translation invariance in stress evaluation. | Patched (reported); eight targeted tests passed for round; full replay PASS. |
| BUG-012 | 4 | Critical | Exact 160 psi material boundary could be incorrectly rejected. | High-precision material-boundary evaluation. | Patched (reported); eight targeted tests passed for round; full replay PASS. |
| BUG-013 | 4 | Critical | Near-zero denominator handling could suppress infinite percentage changes. | Correct zero-denominator handling. | Patched (reported); eight targeted tests passed for round; full replay PASS. |
| BUG-014 | Follow-up | High | [Mesh-dependent clamp transition](#bug-014-mesh-dependent-clamp-transition) in the Redwood study may affect convergence. | Currently take no action. | **CURRENTLY TAKE NO ACTION**. Intentional tapered-spring boundary condition; mesh-transition impact not quantified. |
| BUG-015 | Follow-up | Critical | [PASS with zero eligible samples](#bug-015-pass-with-zero-eligible-samples) | Require eligible samples for each required QoI in both pairs. | **Patched in Redwood**. Reproduced with synthetic archives. |
| BUG-016 | Follow-up | Critical | [Incomplete uniform refinement](#bug-016-incomplete-uniform-refinement) | Verify beam subdivisions for the uniform study. | **Patched in Redwood**. Reproduced in parent validation. |
| BUG-017 | Follow-up | High | [Rounding at the 2% limit](#bug-017-rounding-at-the-2-limit) | Preserve exact arithmetic through the decision. | **Patched in Redwood**. Both decision reversals reproduced. |
| BUG-018 | Follow-up | High | [Inconsistent viewer evidence](#bug-018-inconsistent-viewer-evidence) | Validate complete pair evidence before rendering. | **Patched in Redwood**. Reproduced in viewer input checks. |
| BUG-019 | Follow-up | Critical | [Evidence loss on failed checkpoint replacement](#bug-019-evidence-loss-on-failed-checkpoint-replacement) | Restore the checkpoint and its evidence together on failure. | **Patched in Redwood**. Reproduced with a simulated permission error. |
| BUG-020 | Follow-up | Critical | [Stale PASS after concurrent checkpoint replacement](#bug-020-stale-pass-after-concurrent-checkpoint-replacement) | Lock final verification, publication and checkpoint replacement across processes. | **Patched in Redwood**. Reproduced with a controlled sequence of operations. |
| BUG-021 | Follow-up | High | [Failed convergence returns exit code zero](#bug-021-failed-convergence-returns-exit-code-zero) | Return a distinct nonzero code for a failed study decision. | **Patched in Redwood**. Reproduced with simulated comparison failures. |
| BUG-022 | Follow-up | Critical | [Replay misses understated material peaks](#bug-022-replay-misses-understated-material-peaks) | Recompute all material peaks and rated decisions from the fields. | **Patched in Redwood**. Reproduced in synthetic pair replay. |
| BUG-023 | Follow-up | High | [Replay accepts an incorrect maximum location](#bug-023-replay-accepts-an-incorrect-maximum-location) | Verify the stored readings and percentage at the reported point. | **Patched in Redwood**. Reproduced in synthetic pair replay. |
| BUG-024 | Follow-up | Critical | [Redwood viewers select the baseline model](#bug-024-redwood-viewers-select-the-baseline-model) | Bind imports to the Redwood study and verify load and supports before rendering. | **Patched in Redwood**. Wrong loader reproduced under module execution. |
| BUG-025 | Follow-up | High | [Redwood solver module fails at startup](#bug-025-redwood-solver-module-fails-at-startup) | Resolve the Redwood mesh and shared checks consistently in both launch modes. | **Patched in Redwood**. Reproduced with `--help`. |
| BUG-026 | Follow-up | High | [Verification and solver use different output defaults](#bug-026-verification-and-solver-use-different-output-defaults) | Share output resolution and verify the selected checkpoint directory. | **Patched in Redwood**. Confirmed by source inspection. |
| BUG-027 | Follow-up | Critical | [Contradictory failure records can pass](#bug-027-contradictory-failure-records-can-pass) | Reconcile stored decisions and counts before publication. | **Patched in Redwood**. Reproduced during synthetic finalization. |
| BUG-028 | Follow-up | Critical | [Impossible axial stress evidence can pass](#bug-028-impossible-axial-stress-evidence-can-pass) | Check tension and compression together at each one-sided sample. | **Patched in Redwood**. Reproduced with synthetic pair archives. |
| BUG-029 | Follow-up | High | [Failed revalidation leaves an obsolete PASS](#bug-029-failed-revalidation-leaves-an-obsolete-pass) | Archive a disproven summary consistently across entry points. | **Patched in Redwood**. Reproduced with simulated D3 reassessment. |
| BUG-030 | Follow-up | Critical | [Array layout can erase elastic forces](#bug-030-array-layout-can-erase-elastic-forces) | Accumulate into a contiguous output buffer and test both memory orders. | **Patched in Redwood**. Reproduced in Redwood with Python loops. |
| BUG-031 | Follow-up | High | [Integer inputs can erase elastic forces](#bug-031-integer-inputs-can-erase-elastic-forces) | Use floating-point buffers throughout the contractions or reject integer inputs. | **Patched in Redwood**. Reproduced in Redwood with Python loops. |
| BUG-032 | Follow-up | Critical | [Global residual can miss local stress errors](#bug-032-global-residual-can-miss-local-stress-errors) | Add a scaled residual check and test stress stability across solver tolerances. | **Patched in Redwood**. Reproduced with deliberately perturbed fields. |
| BUG-033 | Follow-up | High | [Interior peaks between samples](#bug-033-interior-peaks-between-samples) | Add interior extrema checks to the sampled screens. | **Patched in Redwood**. Sampling limitation reproduced on a synthetic field. |
| BUG-034 | Follow-up | High | [Shear reversal passes the magnitude screen](#bug-034-shear-reversal-passes-the-magnitude-screen) | Track signed YZ change and eligible reversals alongside magnitude. | **Patched in Redwood**. QoI limitation reproduced on synthetic fields. |
| BUG-035 | Follow-up | Medium | [CSV rounding hides a threshold exceedance](#bug-035-csv-rounding-hides-a-threshold-exceedance) | Export round-trip precision and explicit component decisions. | **Patched in Redwood**. Reproduced with the CSV format. |
| BUG-036 | Follow-up | Critical | [Comparison stamp can misidentify loaded code](#bug-036-comparison-stamp-can-misidentify-loaded-code) | Bind the stamp to imported code and reject source changes. | **Patched in Redwood**. Reproduced in two isolated sessions. |
| BUG-037 | Follow-up | High | [Checkpoint published after mesh replacement](#bug-037-checkpoint-published-after-mesh-replacement) | Recheck the external mesh before invalidating evidence or publishing. | **Patched in Redwood**. Reproduced with a simulated mesh reader. |
| BUG-038 | Follow-up | High | [Invalid mesh setting selects original grid](#bug-038-invalid-mesh-setting-selects-original-grid) | Normalize and validate the mesh selection explicitly. | **Patched in Redwood**. Reproduced with six settings. |
| BUG-039 | Follow-up | High | [Six-point quadrature misses absolute shear](#bug-039-six-point-quadrature-misses-absolute-shear) | Estimate integration error and refine around sign changes. | **Patched in Redwood**. Reproduced on identical synthetic fields across meshes. |
| BUG-040 | Follow-up | High | [Scalar inputs silently populate all free DOFs](#bug-040-scalar-inputs-silently-populate-all-free-dofs) | Validate vector shape before expansion. | **Patched in Redwood**. Reproduced in direct operator calls. |
| BUG-041 | Follow-up | Critical | [Support stress maps can miss interior stresses](#bug-041-support-stress-maps-can-miss-interior-stresses) | Use the 1,387-point evaluation for published stress maps. | **Patched in Redwood**. Visualization limitation reproduced on one synthetic element. |
| BUG-042 | Follow-up | High | [Longitudinal shear can change while convergence passes](#bug-042-longitudinal-shear-can-change-while-convergence-passes) | Check the shear resultant at corresponding points across meshes. | **Patched in Redwood**. Coverage limitation reproduced in synthetic comparison and replay. |
| BUG-043 | Follow-up | High | [Pairwise eligibility can hide a stress drop](#bug-043-pairwise-eligibility-can-hide-a-stress-drop) | Retain eligibility across all three densities at each common point. | **Patched in Redwood**. Reproduced with synthetic fields and pair replay. |
| BUG-044 | Follow-up | High | [Refinement introduces points missing from the first comparison](#bug-044-refinement-introduces-points-missing-from-the-first-comparison) | Evaluate both changes at the same one-sided D3 locations. | **Patched in Redwood**. Reproduced with synthetic fields and pair replay. |
| BUG-045 | Follow-up | Critical | [Solver axes can change without changing the fingerprint](#bug-045-solver-axes-can-change-without-changing-the-fingerprint) | Validate and fingerprint the axes used by the operator before solving and publishing. | **Patched in Redwood**. Reproduced in two small solves. |
| BUG-046 | Follow-up | High | [Direct solver accepts an incorrect load plane](#bug-046-direct-solver-accepts-an-incorrect-load-plane) | Validate the study domain, support planes and traction location at construction. | **Patched in Redwood**. Reproduced with four equal-volume domains. |
| BUG-047 | Follow-up | High | [Standalone comparison removes replay evidence](#bug-047-standalone-comparison-removes-replay-evidence) | Archive superseded artifacts and publish complete pair metadata. | **Patched in Redwood**. Reproduced in a successful synthetic comparison. |
| BUG-048 | Follow-up | High | [Replay failure leaves a published PASS visible](#bug-048-replay-failure-leaves-a-published-pass-visible) | Track replay status separately and gate verified PASS on successful replay. | **Patched in Redwood**. Reproduced with an injected replay discrepancy. |
| BUG-049 | D1-YZ | Critical | [Fresh mesh generation stops on an empty results folder](#bug-049-fresh-mesh-generation-stops-on-an-empty-results-folder) | Accept empty directories and protect existing files. | **PATCHED** · Startup tests passed. |
| BUG-050 | D1-YZ | High | [Old YZ and XZ images survive checkpoint replacement](#bug-050-old-yz-and-xz-images-survive-checkpoint-replacement) | Invalidate both image names in every replacement path. | **PATCHED LOCALLY; final regression suite passed** · Reproduced. |
| BUG-051 | D1-YZ | High | [Averaged maps accept misplaced cell values](#bug-051-averaged-maps-accept-misplaced-cell-values) | Bind the ordered means and cell identities to the report. | **PATCHED LOCALLY; final regression suite passed** · Reproduced. |
| BUG-052 | D1-YZ | Medium | [Clone instructions pin the development branch](#bug-052-clone-instructions-pin-the-development-branch) | Use the default branch for new clones. | **PATCHED** · Published command checked. |
| BUG-053 | D1-YZ | Critical | [Averaging can report a 3 percent change within tolerance](#bug-053-averaging-can-report-a-3-percent-change-within-tolerance) | Bound integration error before issuing a diagnostic decision. | **PATCHED LOCALLY; final regression suite passed** · Synthetic false acceptance in the averaging diagnostic. |
| BUG-054 | D1-YZ | High | [Missing checkpoint leaves an active PASS after revalidation](#bug-054-missing-checkpoint-leaves-an-active-pass-after-revalidation) | Mark disproven evidence stale before returning the error. | **PATCHED LOCALLY; final regression suite passed** · Reproduced during finalization. |
| BUG-055 | D1-YZ | Medium | [Study helper accepts missing or unknown common status](#bug-055-study-helper-accepts-missing-or-unknown-common-status) | Require complete common-grid evidence for a combined PASS. | **PATCHED LOCALLY; final regression suite passed** · Reproduced by direct API call. |
| BUG-056 | D1-YZ | Critical | [Sampled material exceedance escapes acceptance](#bug-056-sampled-material-exceedance-escapes-acceptance) | Include material maxima from every evaluated location in acceptance and replay. | **PATCHED LOCALLY; final regression suite passed** · Synthetic false PASS reproduced. |
| BUG-057 | D1-YZ | Critical | [Full pair replay accepts false supplemental shear results](#bug-057-full-pair-replay-accepts-false-supplemental-shear-results) | Recompute supplemental statistics during replay. | **PATCHED LOCALLY; final regression suite passed** · Reproduced with altered summaries. |
| BUG-058 | D1-YZ | Medium | [Resultant shear rounds down at the material limit](#bug-058-resultant-shear-rounds-down-at-the-material-limit) | Compare exact squared magnitudes before rounding. | **PATCHED LOCALLY; final regression suite passed** · Synthetic false PASS reproduced. |
| BUG-059 | D1-YZ | Critical | [Interior Gauss points escape three-density convergence checks](#bug-059-interior-gauss-points-escape-three-density-convergence-checks) | Extend common evaluation and replay to D3 interior locations. | **PATCHED LOCALLY; final regression suite passed** · Two synthetic false PASS cases reproduced. |

### BUG-049 Fresh mesh generation stops on an empty results folder

**PATCHED** in [b66ffc6](https://github.com/cognitiveforge630/HermiteHex64_Glenn/commit/b66ffc6b77a1066ab44f55c896aab16794d2fb54). At `818438f`, importing the [mesh package](../redwood_1500/mesh/__init__.py) created an empty results directory. The [launcher](../redwood_1500/reproduce.py#L35-L42) then refused to generate any mesh. It now accepts empty directories and refuses populated ones.

The patched command generated 14,400, 98,304 and 786,432 beam cells and rejected a second run. All three [startup regressions](../test_redwood_startup.py) passed again on the reviewed revision. This tests startup and overwrite protection only.

### BUG-050 Old YZ and XZ images survive checkpoint replacement

**Originally unpatched, now patched locally; final regression suite passed** · [Image names](../redwood_1500/view_psi_all.py#L20) · [Invalidation](../study_checks.py#L162-L173) · [Publication](../study_checks.py#L354-L369)

In a temporary results directory, seed D1 tension, shear_yz and shear_xz PNGs alongside a checkpoint and study summary. Replace D1 through `publication(..., checkpoint=1)`. The old tension image and summary disappear, but both shear images remain. The cleanup lists still use the former single `shear` name. A subsequent reader can mistake the previous field's shear for the current one.

Keep the legacy name and add both new names to shared cleanup logic. Test replacement, rollback and preservation of unrelated densities. Existing screenshot provenance was not disproven.

### BUG-051 Averaged maps accept misplaced cell values

**Originally unpatched, now patched locally; final regression suite passed** · [Archive writer](../redwood_1500/neighborhood_means.py#L135-L144) · [Map checks](../redwood_1500/view_means.py#L68-L98)

A two-cell synthetic viewer test retained the IDs and summary but exchanged the mean rows across the densities. The displayed ring-zero XZ changes moved from `[10%, 0%]` to `[0%, 10%]`. Both arrangements passed validation because the count and maximum were unchanged. This could direct refinement to the wrong cell.

Bind the complete ordered archive to its summary, verify the mesh identity and reject a row swap before rendering. Test with a preserved maximum and eligible count.

### BUG-052 Clone instructions pin the development branch

**PATCHED** in [b66ffc6](https://github.com/cognitiveforge630/HermiteHex64_Glenn/commit/b66ffc6b77a1066ab44f55c896aab16794d2fb54). The [installation instructions](../README.md#1-install-in-a-fresh-clone) now use ordinary `git clone`. The previous single-branch command selected the development branch and could miss later fixes on main. Verified by reading the published README.

### BUG-053 Averaging can report a 3 percent change within tolerance

**Originally unpatched, now patched locally; final regression suite passed** · Critical for the averaged diagnostic · [Integration](../redwood_1500/neighborhood_means.py#L16-L48) · [Decision](../redwood_1500/neighborhood_means.py#L73-L88)

On a unit cube use 1, 8 and 64 nested bricks. Prescribe shear `16(z − 0.5)` psi on D1 and 1.03 times that field on D2 and D3. Integrate shear divided by the relevant shear modulus to get displacement, supply the physical slopes and zero the other components. Run YZ and XZ separately. The test supplied these synthetic fields through the loader and ran the published integration and summary functions.

| D1 → D2 mean magnitude | D1 psi | D2 psi | Change |
|---|---:|---:|---:|
| Exact, split at z = 0.5 | 4.000000 | 4.120000 | **3.0000%** |
| Six-point rule per axis | 4.079576 | 4.120000 | 0.99% |
| Eight-point rule per axis | 4.046112 | 4.120000 | **1.8261%** |

Both quadrature orders overestimate the coarse magnitude where the stress changes sign inside the cell. The fine mesh splits at that zero. Both estimates put the change below 2%, so the diagnostic returns `WITHIN` instead of flagging the error. This occurred for each component and its single-component resultant. With one D1 cell, all three ring sizes cover the same volume.

The adaptive treatment in [BUG-039](#bug-039-six-point-quadrature-misses-absolute-shear) covers a different routine. Bound each neighborhood mean and propagate uncertainty through the 3 psi cutoff and 2% comparison, including the resultant. Return `RECHECK` when the bounds cannot settle the decision. Test this case and a genuinely converged control.

The diagnostic is separate from the official pointwise screen. The test establishes a false diagnostic result on synthetic data. It does not show that the published Redwood means are wrong. Recheck affected averages from saved fields before relying on them.

### BUG-054 Missing checkpoint leaves an active PASS after revalidation

**Originally unpatched, now patched locally; final regression suite passed** · [Finalization](../redwood_1500/shear_average.py#L162-L184) · Related to [BUG-029](#bug-029-failed-revalidation-leaves-an-obsolete-pass)

Build passing synthetic pairs with [build_pairs](../redwood_1500/test_hex64.py), finalize, then remove D1.npz in the temporary directory. Re-run `finish()` using the real checkpoint loader with the synthetic mesh reader. It raises `FileNotFoundError` before the existing invalidation handler. The live study.json still reports `PASS` with verification `PENDING`. No new PASS was issued.

Archive or mark the old decision stale when its required live checkpoint is demonstrably missing or invalid. Preserve valid prior evidence for unrelated execution errors. Test both direct finalization and the refresh command.

### BUG-055 Study helper accepts missing or unknown common status

**Originally unpatched, now patched locally; final regression suite passed** · [Combined decision](../redwood_1500/compare.py#L558-L565)

Using the two passing pair reports from the synthetic finalization test, `study_status(pairs)` returned `PASS` without a common report. Explicit common statuses `PENDING` and `FAILED` also yielded `PASS`. The recognized `FAIL` value correctly yielded `FAIL`.

Require an explicit validated common decision and reject missing or unknown states. Keep pair-only decisions separate. The normal three-density command supplies a computed common report. This finding concerns direct callers and does not establish a false production PASS.

### BUG-056 Sampled material exceedance escapes acceptance

**Originally unpatched, now patched locally; final regression suite passed** · Critical · Reviewed revision `b449611` · [Common-grid sampling](../redwood_1500/coverage_checks.py#L92-L127) · [Material acceptance](../redwood_1500/compare.py#L500-L520)

The preceding audit reported a synthetic three-density test with 1, 8 and 64 nested elements. The D1 reported longitudinal shear maximum was 159.7950 psi, but a common D3 sampling location evaluated D1 shear at 160.4787 psi, exceeding the 160 psi reference. Both pair convergence checks, the expanded interior check and the combined study nevertheless reported PASS. Both full pair replays reported zero cell-component discrepancies (11,096 and 88,768 samples per component).

The additional common-grid stress readings are not incorporated into the material maxima. Unlike an unsampled interior peak, this exceedance was already evaluated. Include all evaluated material readings in the rated decisions, preserve their density and physical location, and independently replay the expanded material checks. Add a regression requiring the reported counterexample to fail and a below-limit control to pass.

The preceding audit did not establish an exceedance in the published Redwood study. No production solve or replay was performed for this register update; the synthetic result is recorded from that audit, not newly reproduced here. Exact synthetic field coefficients were not supplied in the audit summary.

### BUG-057 Full pair replay accepts false supplemental shear results

**Originally unpatched, now patched locally; final regression suite passed** · Critical · [Supplemental calculations](../redwood_1500/compare.py#L311-L329) · [Pair replay](../redwood_1500/audit_round5.py#L68-L124)

In the synthetic D1 → D2 comparison described below, all 11,096 eligible XZ samples failed the 2% screen. Maximum changes were 37.5000% for absolute XZ and 11.8309% for resultant shear. The original full pair replay reported zero discrepancies.

To simulate an incorrect report writer, set both supplemental summaries to zero failures, zero maximum change and PASS in the pair JSON and embedded NPZ summary. Refresh the NPZ checksum in the JSON. Leave the displacement fields and primary evidence unchanged. Full D1 → D2 pair replay again returned zero discrepancies. The test required internally consistent altered records. It does not show that an isolated JSON edit escapes detection.

Replay checks primary QoIs and material peaks without independently reconstructing the supplemental summaries. Recompute signed YZ, absolute XZ and resultant eligibility, failures, maxima and statuses, plus YZ reversals. Require the altered case to fail replay and the original case to pass. Keep supplemental outcomes separate from primary acceptance.

### BUG-058 Resultant shear rounds down at the material limit

**Originally unpatched, now patched locally; final regression suite passed** · Medium · [Stress conversion](../study_checks.py#L433-L459) · [Material peaks](../redwood_1500/compare.py#L199-L233) · [Interior checks](../redwood_1500/coverage_checks.py#L130-L148)

For both reproductions use unit-cube coordinates and fill the Hermite values and derivatives from these fields, using the Redwood stiffness matrix D and ordinary float64 division for the coefficients.

~~~python
# A = 96 on D1 and 60 on D2 and D3
ux = (A / D[5, 5]) * (z - z*z/4)
uy = (128 / D[4, 4]) * (z - z*z/4)
uz = 2e-5 * (x - 0.5) * z
~~~

At the D1 origin, calling `precise_stress(..., rational=True)` on the stored derivatives gives a squared YZ/XZ resultant strictly above 160². The magnitude exceeds 160 psi by approximately 5.49 × 10⁻¹⁵ psi. Conversion to float before the material decision yields 160.0 psi. Both pairs, the common screen and the combined study returned PASS. Full pair replays returned zero discrepancies across 11,096 and 88,768 samples per component.

The difference is physically negligible but reverses a strict threshold decision. BUG-012 concerned rejection at equality. Here an above-limit value is accepted. Preserve the exact comparison of `YZ² + XZ²` against the squared limit through acceptance and replay. Test equality and values immediately above and below it, rounding only for display.

### BUG-059 Interior Gauss points escape three-density convergence checks

**Originally unpatched, now patched locally; final regression suite passed** · Critical · Reviewed source as of 2026-12-28 · [Common screen](../redwood_1500/coverage_checks.py#L92-L127) · [Interior evaluation](../redwood_1500/coverage_checks.py#L149-L184) · Related to BUG-043 and BUG-044

The common three-density screen uses the scheduled 1,387 locations per D3 cell. The additional 512 Gauss locations are evaluated separately for each adjacent pair. Consequently, D3 interior evaluations can leave a D1 → D2 failure undiscovered. Union eligibility across all three densities is also absent at these locations.

Two synthetic tests used unit cubes with 1, 8 and 64 nested cells. They populated Hermite values and derivatives from polynomial displacement fields, using the Redwood stiffness matrix, synthetic mesh readers and checkpoint stamps, and Python execution without Numba acceleration. No equilibrium solve was performed.

| Test at a shared interior location | D1 YZ psi | D2 YZ psi | D3 YZ psi | Missed D1 → D2 change |
|---|---:|---:|---:|---:|
| Near the eligibility floor | 2.608474469 | 2.999999 | 3.000001 | 15.009713% |
| Above the eligibility floor | 50.0000 | 51.0025 | 51.0025 | 2.0050% |

Both pair comparisons, the scheduled common screen and finalization returned PASS in each test. Full pair replays returned zero discrepancies for 11,096 and 88,768 samples per component. In the second test, the reported D1 → D2 maximum was 1.9998%. Evaluating all three fields at the common D3 Gauss locations found 1,024 failing shear samples in each test. Controls with D3 near-floor Y displacement scaled by 0.999999, and with the second test's refined shear deviation from 50 psi scaled by 0.99, yielded zero failures under the expanded Gauss check.

For reproducibility, let z0 be the third eight-point Gauss node on [0,1], divided by four (approximately 0.059308448760458876). Integrate the following shear functions along Z, divide by D[4,4], and store Y displacement and all corresponding Hermite derivatives. Use ux = 0 and uz = 2e-5 (x - 0.5) z for the other components.

* Near-floor case, define g(z) = 3 + 3(z-z0)^2(z-0.5). D1 shear is g(z) - 1e-6 - 0.5(1-z)^4, D2 shear is g(z) - 1e-6, and D3 shear is g(z) + 1e-6.
* Above-floor case, D1 shear is 50 psi. On D2 and D3, set b = 5/(1-12z0), p(z) = (1-2z)^5(1+2bz). For z < 0.5 use 50 + 1.0025 p(z)/p(z0). For z >= 0.5 use 50 + 0.9999(2z-1). Choose integration constants for continuous Y displacement at z = 0.5.

Extend common evaluation and independent replay to all D3 Gauss locations and retain common eligibility for both adjacent comparisons. Preserve one-sided element values. Include the failing cases and below-tolerance controls in regression coverage. Adaptive search locations also need a consistent three-density comparison policy.

This is an extension of the coverage gaps underlying BUG-043 and BUG-044 to the newer interior checks. The published Redwood study already reports FAIL. No production fields were replayed in this review, and no published stress error was established.

### BUG-014 Mesh-dependent clamp transition

**CURRENTLY TAKE NO ACTION** · 2026-12-28 · [Redwood support mask](../redwood_1500/hex64.py#L77-L81)

The documented `z < -1` rule releases the support plane at Z = −1 in from the fully fixed Redwood support mask (separate symmetry constraints may apply). The geometric VTK tags retain Y-only restraints on the outer Y faces, but the actual Redwood solver replaces those restraints with tapered Y-bearing springs, as documented in the README. Thus the release is not by itself evidence of a defect. If a fully fixed interface at Z = −1 was intended instead, the final element below it can still deform and its transition width changes with refinement. Archived D1–D3 effective restraints and the numerical impact of an alternative interface have not been independently verified. Do not count this as a confirmed study-changing defect.

To reproduce, apply `support()` and `free_mask()` to uniform stub grids from −3 to 0 in with 12, 24 and 48 elements. The last fully fixed support lies at −1.083333, −1.041667 and −1.020833 in respectively. The first free plane stays at −1 in.

Author clarification (2026-12-28): the Z = −1 in plane is intentionally released from the deep Dirichlet clamp, with maximum distributed Y-bearing spring stiffness at the outer Y faces. Fully fixing that plane would change the intended support model. Currently take no action: no patch or rerun is requested. Retain the mesh-dependent transition as a modeling observation; its numerical impact has not been independently quantified. Do not count this as a confirmed defect.
| R5-A | 5 | Critical audit finding | Missing or misplaced eligible readings could evade evidence checks. | Packed eligibility masks and digest evidence. | Patch reported; digests present in both replay reports; independent full mask replay not confirmed. |
| R5-B | 5 | Critical audit finding | Material proximity accumulation defect. | Correct accumulation of near-limit material evidence. | Patch reported; both material screens passed; targeted edge-case evidence not supplied. |
| R5-C | 5 | Audit finding | Stale report regeneration needed strengthening. | Prepare regeneration of stale reports. | Patch reported; targeted stale-report test not supplied. |

R5-A/B/C are local register labels, not asserted original bug numbers. Exact source paths for rounds 2–5 are not available in the recovered summaries.

### BUG-015 PASS with zero eligible samples

**Patched in Redwood** · [Comparison code](../redwood_1500/compare.py)

For both density pairs, supply synthetic one-cell archives with all 1,387 samples per component below the 3 psi floor, empty eligibility and failure masks, zero maxima and matching summaries and hashes. Both `validate_pair()` calls returned true and `study_status()` returned PASS. Return INSUFFICIENT_DATA when any required QoI has no eligible samples in either pair.

### BUG-016 Incomplete uniform refinement

**Patched in Redwood** · [Mesh reader](../redwood_1500/mesh.py)

Starting from D1, add symmetric X and Y subdivisions near the outer faces and add Z subdivisions only inside the stub. Repeat once. `parents()` accepted both grids even though 8,640 of 12,288 and then 12,288 of 16,320 beam parents remained unsplit. For the uniform study, verify eight children per beam parent, half widths on each axis and conserved volume. Keep adaptive refinement rules separate.

### BUG-017 Rounding at the 2% limit

**Patched in Redwood** · [Precision checks](../study_checks.py) · [Percentage screen](../redwood_1500/compare.py)

At the origin, set only the physical Z derivative of Y displacement to the values below. Use the Redwood shear modulus of 84,700 psi. Run `resolve_thresholds()` followed by `screen()`. Converting exact stresses back to floats before the decision reverses these borderline results.

| Coarse derivative | Fine derivative | Exact decision from stored DOFs | Observed |
|---:|---:|---|---|
| 3.58913813459268e-05 | 3.6609208972845336e-05 | FAIL | PASS |
| 3.553719008264463e-05 | 3.624793388429752e-05 | PASS | FAIL |

For eligible magnitudes with positive coarse value a and fine value b, evaluate `50 * abs(b - a) <= a` using exact arithmetic before rounding for display.

### BUG-018 Inconsistent viewer evidence

**Patched in Redwood** · [QoI viewer](../redwood_1500/view_qoi.py)

With checkpoint loading and the pair stamp stubbed for an isolated test, supply matching beam IDs and stamp, zero counts and maxima, and nonzero failure bits. The input checks in `maps()` accepted the contradiction. Run the full pair validator before displaying or saving maps and reject inconsistent evidence.

These four isolated tests do not establish that the published D1–D3 results are incorrect.

### BUG-019 Evidence loss on failed checkpoint replacement

**Patched in Redwood** · [Checkpoint save](../redwood_1500/solve.py#L115-L116) · Related to BUG-010

In a temporary results directory, create an existing D2 checkpoint, both pair JSON files, study.json and a D2 shear image. Simulate a permission error on the final replacement after `invalidate_checkpoint()`. The old checkpoint survived, but both pair reports, the study summary and the image were deleted. Back up affected files and verify that a failed save restores the complete prior state.

### BUG-020 Stale PASS after concurrent checkpoint replacement

**Patched in Redwood** · [Report publication](../study_checks.py#L301)

Stage a PASS for the old D2 checkpoint. After the final input check but before publication, invalidate the old evidence and replace D2. Completing publication left the old PASS alongside the new checkpoint in a synthetic test. Use one cross-process lock for all writers to the results directory. Recheck input fingerprints while holding the lock and keep it through publication. Confirm that a changed checkpoint prevents publication of the stale report.

### BUG-021 Failed convergence returns exit code zero

**Patched in Redwood** · [Comparison CLI](../redwood_1500/compare.py#L437) · [Pair runner](../redwood_1500/shear_average.py#L158)

With simulated failed pair results, the three-level comparison printed `FAIL` and exited with code 0. Automation relying on exit status alone can mistake that for a passing study. Review also found that standalone `shear_average.py --pair 2` skips the final status decision. The PowerShell launcher separately checks the pair JSON. Return a distinct nonzero code for a failed QoI or material screen and test both single-pair and full-study commands.

### BUG-022 Replay misses understated material peaks

**Patched in Redwood** · [Pair replay](../redwood_1500/audit_round5.py) · [Round 6 caller](../redwood_1500/audit_round6.py) · [Evidence checks](../study_checks.py)

The pair replay recomputes ZZ and YZ for convergence. It can miss an incorrect material decision because longitudinal shear also depends on XZ.

In a synthetic one-parent, eight-child comparison, set XZ shear to 200 psi and vary fine YZ shear from 10 to 10.10 psi. The primary comparison correctly computed a fine resultant peak of 200.2549 psi, above the 160 psi reference. Replace both reported resultant peaks with 11 psi, set the material decision to passing and update the embedded summary and file hashes consistently. Full pair replay reported zero discrepancies across 11,096 samples per component.

Recompute all six stress components on both meshes. Compare the five derived material peaks against the saved values and independently verify each rated decision. Keep transverse principal tension unrated. The regression should reject the altered evidence even when the pointwise convergence screen passes.

### BUG-023 Replay accepts an incorrect maximum location

**Patched in Redwood** · [Pair replay](../redwood_1500/audit_round5.py) · [Evidence checks](../study_checks.py)

In a separate run of the synthetic comparison, the maximum YZ change was 1% at (0.05, 0.05, 1.00) in, from 10.00 to 10.10 psi. Change the stored sample index and coordinates to (0, 0, 0.50) in and the readings to 10.00 and 10.05 psi. Retain the 1% maximum and reconcile the embedded summary and hashes. Full pair replay reported zero discrepancies even though the selected point changed by only 0.5%.

Recompute the one-sided readings at the saved element and sample index. Verify the coordinates, both readings, eligibility and percentage against the replayed maximum. Accept any eligible point tied for that maximum.

Both findings concern synthetic evidence checks. Neither establishes an error in the published D1–D3 results.

### BUG-024 Redwood viewers select the baseline model

**Patched in Redwood** · Critical · [Stress viewer](../redwood_1500/view_psi.py) · [QoI viewer](../redwood_1500/view_qoi.py) · Related to BUG-004

From the repository root, compare the following launch modes in an isolated output directory. Inspect the selected solver, load, support model and results path at entry to `load()`.

| Viewer | Direct script | Module |
|---|---|---|
| Stress | `python redwood_1500/view_psi.py --level 2` | `python -m redwood_1500.view_psi --level 2` |
| QoI | `python redwood_1500/view_qoi.py all --level 2 --save` | `python -m redwood_1500.view_qoi all --level 2 --save` |

Direct execution selected the 1,500 lbf tapered model. Module execution resolved the root solver and the 7,000 lbf baseline without tapered springs. Both viewer titles hardcode 1,500 lbf. With compatible baseline evidence present, the viewers could mislabel results and write images into the baseline directory. The isolated test stopped before checkpoint loading and rendering.

**Patch and regression test.** Use study-specific imports, verify the expected load and support model, and derive labels from verified model data. Test both launch modes with both studies present. Reject mismatches before rendering and verify that baseline images remain untouched.

**Published RC1 study.** No impact identified. The [README](../README.md) uses direct viewer scripts and the [study launcher](../redwood_1500/run_study.ps1) runs from the Redwood directory. The reported D3 shear of 70.3153 psi is consistent with the 1,500 lbf load. The original production checkpoints were not independently replayed in this audit.

### BUG-025 Redwood solver module fails at startup

**Patched in Redwood** · High · [Solver](../redwood_1500/solve.py)

From the repository root, run `python -m redwood_1500.solve --help`. The root mesh module supplies the wrong `HERE`, so the solver looks for `study_checks.py` above the repository and raises `FileNotFoundError` before displaying help.

**Patch and regression test.** Resolve the study modules explicitly and locate shared checks relative to the solver file. Verify that both module and direct-script invocation display help successfully and select the same Redwood model and output directory in planning mode.

### BUG-026 Verification and solver use different output defaults

**Patched in Redwood** · High · [Output paths](../output_paths.py) · [Round 6 launcher](../redwood_1500/run_round6.ps1) · [Round 6 audit](../redwood_1500/audit_round6.py)

With `FEM_HEX64_OUTPUT_ROOT` unset at both process and user scope, the solver defaults to `<repo>/outputs`. Both Round 6 entry points default to the sibling directory `<repo>_Outputs`. Verification may fail to find current checkpoints or select a different set. No incorrect production verification was observed.

**Patch and regression test.** Use one output resolver for solving and verification. Test all three entry points with the variable unset and with an explicit absolute path. Compare the resolved D1–D3 checkpoint paths before starting verification, including a case where both candidate directories exist.

### BUG-027 Contradictory failure records can pass

**Patched in Redwood** · Critical · [Finalization](../redwood_1500/shear_average.py#L119-L155) · [Pair validation](../study_checks.py#L237-L298)

Start with passing synthetic pair archives. In the D1–D2 JSON, retain `passed=true` and `failed_cells=0`, then set `qoi_pass=false`, `used_patch_average=true` and `outside_shear_failures=1`. Finalization overwrote `qoi_pass` with true in the combined summary and published PASS despite the remaining contradictions. The separate Round 6 replay checks some of these fields.

**Patch and regression test.** Compare the stored decision with the recomputed decision before assigning either value. Require strict pointwise acceptance without an averaging override and reconcile outside-patch shear failures with the per-cell evidence. Test each contradiction independently and together. Reject the inconsistent input without rewriting its decision.

### BUG-028 Impossible axial stress evidence can pass

**Patched in Redwood** · Critical · [Stress decomposition](../redwood_1500/compare.py#L36-L39) · [Eligibility and failure masks](../redwood_1500/compare.py#L220-L242)

In synthetic pair archives, mark tension and compression eligible at the same one-sided sample. Report 10 psi for both on each mesh, zero change and no failures. Keep counts, masks and summaries consistent with those entries. Finalization returned PASS even though a single signed ZZ stress cannot yield both positive values on one mesh.

**Patch and regression test.** Reject simultaneous positive tension and compression readings from the same mesh and sample. A sign reversal between meshes can make both components eligible. Under the current 3 psi floor and 2% rule, both must then fail at that sample. Test the impossible passing case, a genuine sign reversal and valid extrema at separate points.

### BUG-029 Failed revalidation leaves an obsolete PASS

**Patched in Redwood** · High · [D3 command-line path](../redwood_1500/shear_average.py#L158-L172) · [Publication](../study_checks.py#L301)

Create a passing synthetic study, remove the required D1–D2 CSV and simulate D3 reassessment through `--pair 3`. Validation rejected the incomplete evidence, but the old `study.json` remained visible as PASS. Direct `finish()` archived the same invalid summary. This case requires no concurrent writer.

**Patch and regression test.** Apply the same invalidation policy to both paths when evidence supporting the published summary is proven invalid. Preserve the historical files. Check that neither path leaves an active PASS after the missing-CSV test and that an unrelated failed rerun preserves a valid prior study.

These isolated tests used synthetic evidence and stubbed field loading. They do not establish an error in the published D1–D3 results.

### BUG-030 Array layout can erase elastic forces

**Patched in Redwood** · Critical · [System.elastic()](../redwood_1500/hex64.py#L156-L169)

For a Fortran-contiguous displacement field, `np.zeros_like(v)` preserves the memory order. The default C-order `out.reshape(-1, 3)` can then allocate a copy. Accumulation updates the copy and leaves the returned elastic force array at zero.

**Reproduction.** Construct a quarter system with full axes X = [0, 2, 4], Y = [0, 4, 8] and Z = [−3, −1, 0, 12] inches. For a direct operator test, prescribe axial displacement 0.001 Z and physical axial slope 0.001 at every support, with all other entries zero. Evaluate half the displacement–force dot product for identical float64 fields in C and Fortran order. The expected energy was 68.40877731771016 lbf·in. C order returned 68.40877731771050 and Fortran order returned zero.

**Patch and regression test.** Allocate a C-contiguous float64 output and ensure the accumulation view shares its memory. Compare the full elastic force vectors and strain energies for C-order, Fortran-order and strided copies of the same field.

### BUG-031 Integer inputs can erase elastic forces

**Patched in Redwood** · High · [Tensor contraction](../redwood_1500/fast.py) · [Operator](../redwood_1500/hex64.py#L156-L169)

The contraction and accumulation buffers inherit the input dtype. Integer buffers truncate fractional intermediate values before the remaining tensor operations.

**Reproduction.** Construct a quarter system with full axes X = [0, 0.5, 2, 3.5, 4], Y = [0, 0.25, 4, 7.75, 8] and Z = [−3, −1, 0, 0.25, 12] inches. Set only `v[2, 2, 14, 1] = 1`. Call `System.elastic(v)` with float64 and int64 copies. The float64 elastic vector norm was 59,416.1216 and the strain energy was 26,850.3941 lbf·in. Both were zero for int64.

**Patch and regression test.** Convert inputs to contiguous float64 before the first contraction or reject unsupported types explicitly. Test the unit displacement through both the operator and standalone contraction routines.

**Scope of BUG-030 and BUG-031.** The Redwood tests ran the contraction loops in Python because Numba was unavailable. Repeat them with Numba enabled. Source inspection found the same pattern in the baseline, continuous, spring_z0 and tapered variants. The standard solver expands into C-contiguous float64 storage and the checkpoint reader enforces that layout and dtype. No impact on the published D1–D3 study was identified.

### BUG-032 Global residual can miss local stress errors

**Patched in Redwood** · Critical validation weakness · [PCG acceptance](../redwood_1500/solve.py#L96-L99) · [Equilibrium check](../study_checks.py#L102-L115) · [Element operator](../redwood_1500/hex64.py)

The Euclidean residual combines contributions from displacement and derivative equations with different physical units and scales. A small global residual alone does not establish local stress accuracy. In this test, even a field below the requested 1e-10 target crossed the 3 psi eligibility floor after a deliberately constructed perturbation.

| Test field | Relative residual | Preconditioned relative residual | Corner ZZ (psi) | Corner YZ (psi) |
|---|---:|---:|---:|---:|
| Ordinary PCG | 8.753e-11 | 2.116e-11 | 0.5486 | 0.0995 |
| Small perturbation | 8.760e-11 | 3.303e-7 | 7.4176 | −0.9440 |
| Large perturbation | 3.536e-10 | 3.303e-5 | 687.4482 | −104.2444 |

All three fields passed the 1e-8 equilibrium check. The large perturbation exceeded the 625 psi axial tension reference at the corner.

**Reproduction.** Use the 1,500 lbf Redwood quarter solver with full axes X = [0, 0.125, 2, 3.875, 4], Y = [0, 0.0625, 4, 7.9375, 8] and Z = [−3, −1, 0, 11.9375, 12] inches. Solve the 10,140 free unknowns at 1e-10. At (0, 0, 12), select the corner element columns corresponding to local tensor indices `[:6, :6, 2:, :]`, leaving its three shared faces unchanged. Let A contain those stiffness columns with all rows retained and g be the corresponding corner ZZ stress row. Use an SVD of A to construct a direction proportional to `(AᵀA)⁻¹gᵀ`. Scale its induced force norm to 9e-9 times the production D3 quarter load norm (4.3216420831), then repeat at one hundredth of that amplitude. Add each perturbation separately to the small solved field and recheck equilibrium and corner stresses.

**Patch and regression test.** Retain the ordinary residual and evaluate `sqrt((rᵀ M⁻¹ r)/(Fᵀ M⁻¹ F))` with the existing preconditioner. Calibrate a threshold across mesh densities and require the regression to flag both disturbed fields. Check pointwise stress stability as PCG tolerances tighten. A preconditioned residual alone cannot bound pointwise error.

**Scope.** Ordinary runs on the small model produced stable corner stresses from requested tolerances 1e-10 through 1e-13. Tests used equivalent SciPy/NumPy contractions because Numba was unavailable. Repeat with the accelerated kernels. The production D1–D3 checkpoints were not replayed, and these tests do not establish an error in the published study.

### BUG-033 Interior peaks between samples

**Patched in Redwood** · High · Sampling limitation · [Sample generation](../redwood_1500/compare.py#L20-L30)

A synthetic one-parent, eight-child comparison passed both screens and independent QoI replay at all 11,096 scheduled shear samples. The coarse YZ shear was 157 psi and XZ shear was zero. The fine field exceeded both limits between samples.

| Evaluation | Fine shear (psi) | Change from coarse |
|---|---:|---:|
| Scheduled maximum | 159.950 | 1.879% |
| Interior peak at local Z ≈ 0.041877 | 162.463 | 3.479% |

**Reproduction.** On the unit cube, let t = min(2z, 1). Use fine YZ shear 157 + 2.95 P(t) psi, where P is a NumPy Chebyshev series with domain [0, 1] and coefficients `[0.25405093, -0.42708333, 0.55923446, -0.35590278, 0.24594907, -0.21701389, -1.05923446]`. Integrate shear divided by the YZ shear modulus along z to obtain Y displacement and supply the corresponding Hermite slopes.

**Proposed check.** Retain the existing sampling grid. Test additional Gauss points and adaptive searches for interior extrema. The first of eight Gauss–Legendre points mapped to [0, 1] detects this example at about 161.847 psi. Additional samples alone cannot guarantee a continuous bound.

### BUG-034 Shear reversal passes the magnitude screen

**Patched in Redwood** · High · QoI limitation · [Stress components](../redwood_1500/compare.py#L36-L39)

Use linear Y displacements with Z slopes of +10/Gyz and −10/Gyz on the coarse and fine meshes respectively, with Gyz in psi. Signed YZ shear changes from +10 to −10 psi. The magnitude comparison and independent replay reported zero failures across 11,096 eligible shear samples. The signed relative change is 200%.

**Proposed check.** Preserve the documented absolute-shear QoI. Separately record signed change and flag eligible direction reversals. Test equal magnitudes with opposite signs, identical signed values and crossings of the 3 psi eligibility floor.

BUG-033 and BUG-034 demonstrate limits of the documented criteria using synthetic fields. Neither establishes a failure in the published D1–D3 equilibrium solutions.

### BUG-035 CSV rounding hides a threshold exceedance

**Patched in Redwood** · Medium · Reporting defect · [CSV export](../redwood_1500/compare.py#L370-L377)

For coarse and fine readings of 100 and 102.000000000001 psi, the calculated change is 2.0000000000009948%. The internal decision is FAIL. Formatting with `%.12g` writes `2`, so a reader applying the ≤2% rule to the CSV alone can reach the opposite decision.

**Patch and regression test.** Export float64 percentages with 17 significant digits and explicit per-component decisions. Update the CSV validator and readers together. Round-trip cases immediately below, at and above 2% and confirm that the exported decisions agree with the internal results.

### BUG-036 Comparison stamp can misidentify loaded code

**Patched in Redwood** · Critical · [Comparison stamp](../redwood_1500/compare.py#L115-L131)

The stamp reads current files from disk. An existing Python process can still be executing an earlier implementation when the first stamp is calculated.

**Reproduction.** In an isolated copy, import the comparison module, then change the material shear calculation on disk from the YZ/XZ resultant to absolute YZ. Start a second session using the edited file. With identical synthetic checkpoint metadata, both sessions produced the same stamp. For YZ = 100 psi and XZ = 130 psi, the first calculated 164.0122 psi (FAIL) and the second 100 psi (PASS) against the 160 psi reference. This test exercised the material decision and stamp, without publishing a full study.

**Patch and regression test.** Capture source identities at import and verify them before comparison and publication. Reject the stale session after a source edit and confirm that a fresh session identifies the new implementation.

### BUG-037 Checkpoint published after mesh replacement

**Patched in Redwood** · High · [Checkpoint publication](../redwood_1500/solve.py#L107-L116)

The solver rechecks the in-memory mesh. A replacement of its external input can go undetected until the next load. In a 64-cell test with 10,140 free unknowns, change the X coordinates supplied by the mesh reader from [0, 1, 2, 3, 4] to [0, 0.75, 2, 3.25, 4] after loading and before CG completes. The solve saved a checkpoint after 100 iterations with relative residual 8.4674e-11. Reload rejected it as stale. Restoring the original mesh allowed reload. This test used a simulated file reader and equivalent SciPy/NumPy contractions.

**Patch and regression test.** Record the input mesh identity when reading it and revalidate the external input before invalidating existing evidence or replacing a checkpoint. Verify that a changed input aborts publication and leaves prior artifacts intact.

### BUG-038 Invalid mesh setting selects original grid

**Patched in Redwood** · High · [Mesh selection](../redwood_1500/mesh.py#L15)

In separate processes, set `HEX64_MESH` before importing the reader. Only `refined` selected the refined grid. The values `REFINED`, `refined` followed by a space, `foo`, an empty string and `original` all selected the original grid without warning.

**Patch and regression test.** Trim whitespace and normalize case. Accept only `refined` and `original`, reject empty or unknown values, and preserve the refined default when unset. Check both the mesh filename and output directory for every accepted case.

No impact on the published RC1 study was established for these three findings. The documented launcher explicitly selects `refined`.

### BUG-039 Six-point quadrature misses absolute shear

**Patched in Redwood** · High · [Shear integration](../redwood_1500/shear_average.py#L10-L29) · [Volume averages](../redwood_1500/shear_average.py#L40-L59)

On the unit cube, prescribe YZ shear in psi as `a + 50 P6(2z − 1)`, where P6 is the sixth Legendre polynomial. Integrate shear divided by the YZ shear modulus along Z to obtain Y displacement. Supply the corresponding physical slopes and sample the same field on 1, 8 and 64 uniform bricks. Compare the volume-weighted six-point-per-axis result with the exact mean magnitude obtained by splitting the integral at the stress zeros.

| Offset a (psi) | Exact mean (psi) | 1 brick | 8 bricks | 64 bricks |
|---:|---:|---:|---:|---:|
| 0 | 11.9247 | ≈ 0 | 12.6207 | 12.0133 |
| 5 | 12.2767 | 5.0000 | 13.1565 | 11.3463 |

With zero offset, all six Z quadrature points on the single brick coincide with roots. With a 5 psi offset, the diagnostic reports a 163.13% change from 1 to 8 bricks for an unchanged field. These averages are supplemental. The strict pointwise acceptance screen is separate.

**Patch and regression test.** Compare successive quadrature orders, subdivide around sign changes and flag unresolved integrals. Check both fields against their exact mean magnitudes on every mesh and verify that refinement alone produces no change beyond integration tolerance.

### BUG-040 Scalar inputs silently populate all free DOFs

**Patched in Redwood** · High · [Displacement expansion](../redwood_1500/hex64.py#L141-L145)

In a 2,940-free-DOF quarter system, call `System.action()` and `System.precondition()` directly with `0.001`, `np.array([0.001])` and `np.full(2940, 0.001)`. Boolean assignment in `expand()` broadcasts the first two inputs across every free DOF. All three yield the same stiffness-action norm (20,871.04067) and preconditioner output norm (2.0354174). A (2940, 1) column instead raises a NumPy indexing error.

**Patch and regression test.** Require the expected vector length before assignment. Explicitly normalize or reject column vectors. Test scalars, singleton arrays, incorrect lengths and valid vectors through both operators. The isolated test used equivalent NumPy/SciPy contractions. The standard CG workflow supplies full-length vectors.

Neither finding establishes an error in the published D1–D3 results.

### BUG-041 Support stress maps can miss interior stresses

**Patched in Redwood** · Critical visualization limitation · [PSI viewer](../redwood_1500/view_psi.py#L14-L49) · [Stress operator](../redwood_1500/compare.py#L54-L80)

At the 64 supports, first derivatives determine stress directly. The 192 displacement values and 768 mixed derivative DOFs can affect interior stresses without changing those support readings. Unlike BUG-033, the existing 1,387-point screen already detects the following peaks.

**Reproduction.** Use one 0.125 × 0.0625 × 0.0625 in element. Initialize `v = np.zeros((8, 8, 8, 3))` and set only `v[2, 3, 3, 2] = 0.25`, the mixed YZ derivative of axial displacement. Compare `stress_maps()` with the full six-component operator at the scheduled points.

| Peak (psi) | 64 supports | 1,387 samples |
|---|---:|---:|
| von Mises | 0 | 2,542.27 |
| Axial compression | 0 | 2,675.25 |
| Axial tension | 0 | 2,586.38 |
| Absolute YZ shear | 0 | 198.74 |

**Proposed patch and regression test.** Default published maps to the 1,387-point evaluation and retain a clearly labeled support-only diagnostic. Check all four displayed peaks against the sampled values above. Label the sampling method on every export.

### BUG-042 Longitudinal shear can change while convergence passes

**Patched in Redwood** · High convergence coverage limitation · [QoI selection](../redwood_1500/compare.py#L36-L39) · [Material screen](../redwood_1500/compare.py#L133-L142)

The convergence screen tracks absolute YZ shear. The material screen compares the combined YZ and XZ shear magnitude against 160 psi. Passing both screens does not establish convergence of that resultant.

**Reproduction.** On a unit cube with one coarse brick and eight fine bricks, prescribe 10 psi YZ shear on both grids. Set XZ shear to 5 psi on the coarse grid and 150 psi on the fine grid using linear displacement fields. Keep the axial field unchanged with eligible tension and compression samples. The resultant increased from 11.1803 to 150.3330 psi (1,244.62%). Both material screens passed. All 11,096 eligible YZ comparisons passed and the independent QoI replay reported zero discrepancies. The saved material peaks were correct.

**Proposed patch and regression test.** Add pointwise convergence checks for the longitudinal resultant and absolute XZ shear alongside the existing YZ check. Require this example to fail resultant convergence while continuing to pass the material limit. Include a control with identical shear components on both grids.

Both findings use synthetic fields. The README documents the current sampling and QoI scope. These tests do not establish an error in the published RC1 equilibrium results.

### BUG-043 Pairwise eligibility can hide a stress drop

**Patched in Redwood** · High · [Eligibility calculation](../redwood_1500/compare.py#L41-L52)

On a unit cube with 1, 8 and 64 nested elements, prescribe YZ shear in psi as follows. Integrate each field along Z after dividing by the YZ shear modulus to obtain Y displacement. Supply the corresponding Hermite slopes.

| Density | Shear as a function of normalized z | At z = 0 |
|---|---|---:|
| D1 | `3.01 + 0.039z` | 3.01 psi |
| D2 | `2.99 + 0.039z` | 2.99 psi |
| D3 | `2.99 + 0.039z − 2.99(1 − 4 min(z, 0.25))` | 0 psi |

At z = 0, D1 → D2 passed with a 0.6645% change. D2 → D3 excluded the 100% drop because both readings were below 3 psi. Both pairs had eligible samples elsewhere. The combined screen passed and independent pair replay found zero discrepancies.

**Proposed check.** For each QoI at a common one-sided point, retain both comparisons when any of the three magnitudes reaches 3 psi. Require this case to flag the D2 → D3 drop. Test a control with all three readings below the floor.

### BUG-044 Refinement introduces points missing from the first comparison

**Patched in Redwood** · High · [Sampling](../redwood_1500/compare.py#L20-L29) · [Physical evaluation](../redwood_1500/compare.py#L280-L288) · [Study decision](../redwood_1500/compare.py#L431-L434)

D1 → D2 uses D2 sample locations. D2 → D3 uses D3 locations without revisiting D1 at newly introduced points. Within one D2 parent, the eight D3 children have 9,577 distinct coordinates, including 8,190 absent from the parent's 1,387-point schedule. These counts deduplicate coordinates only for illustration. Preserve one-sided readings during evaluation.

**Reproduction.** Use the unit cube and refinement sequence from BUG-043. Set D1 shear to 50 psi. Use `50 + 0.95 P(min(2z, 1))` psi on both D2 and D3, with the Chebyshev series P from [BUG-033](#bug-033-interior-peaks-between-samples). All shear readings exceed the floor. The reported maximum changes were 1.900000% and approximately zero. Both pairs passed and replay found zero discrepancies. At the scheduled D3 point (0, 0, 0.025), the three readings were 50.000000, 51.736952 and 51.736952 psi. The first change there was **3.473904%**, above 2%.

**Proposed check.** Map every D3 sample to the corresponding D2 and D1 parents on the same side. Evaluate both successive changes there using common eligibility. Require the example to fail D1 → D2 at the specified point and identical fields to pass. Keep the pairwise results available for diagnosis.

These synthetic tests demonstrate limitations of the documented pairwise screen. The published RC1 checkpoints have not been evaluated against the proposed stronger three-density criterion.

### BUG-045 Solver axes can change without changing the fingerprint

**Patched in Redwood** · Critical · [Model fingerprint](../redwood_1500/solve.py#L25-L36) · [Operator construction](../redwood_1500/solve.py#L74) · [Checkpoint publication](../redwood_1500/solve.py#L107-L116)

The solver builds its operator from mutable `m.axes`. The fingerprint covers `m.xyz`, `m.cells` and `m.free` but omits the independently allocated axes. Unlike BUG-037, this case requires no external file change.

**Reproduction.** In a temporary results directory, solve and reload a 64-cell model with 10,140 free quarter-domain unknowns. Use X = [0, 1, 2, 3, 4], Y = [0, 2, 4, 6, 8] and Z = [−3, −1, 0, 6, 12] inches. Change only `m.axes[2][3]` from 6 to 2 and solve again. The two solves converged in 100 and 103 iterations with relative residuals of 8.47e−11 and 8.87e−11. Both had the same model fingerprint. The second checkpoint replaced the first. Reloading against the original geometry correctly rejected the replacement with an equilibrium residual of 21.85786.

**Proposed patch and regression test.** Compare each axis with the sorted unique coordinates in the corresponding column of `m.xyz`. Include the operator axes in the model identity and check consistency before solving and before invalidating prior evidence. Reject the inconsistent mesh and verify that the original checkpoint still loads.

### BUG-046 Direct solver accepts an incorrect load plane

**Patched in Redwood** · High · [System constructor](../redwood_1500/hex64.py#L102-L130) · [Model description](../study_checks.py#L36) · [VTK domain check](../redwood_1500/mesh.py#L53)

The direct constructor applies traction at the final Z support while the model description specifies Z = 12 in. The integrated force check alone cannot detect a shifted load plane.

**Reproduction.** Call `System(axes, quarter=True)` directly with the X and Y axes from BUG-045. All four domains passed the load check and converged.

| Z coordinates (in) | Loaded Z (in) | Relative residual |
|---|---:|---:|
| −3, −1, 0, 6, 12 | 12 | 8.47e−11 |
| −9, −1, 0, 3, 6 | 6 | 9.40e−11 |
| −15, −10, −5, −1, 0 | 0 | 8.29e−11 |
| −16, −10, −5, −2, −1 | −1 | 6.17e−11 |

**Proposed patch and regression test.** Apply the standard VTK reader's domain and interface checks to direct study construction. Verify the actual traction plane and applied moment. Accept the reference domain and reject the other three before solving.

Both tests used equivalent SciPy/NumPy contractions without Numba. BUG-045 used a simulated VTK reader. The standard reader checks domain bounds and initially derives consistent axes. Neither test establishes an error in the published D1–D3 results.

### BUG-047 Standalone comparison removes replay evidence

**Patched in Redwood** · High · [Standalone comparison](../redwood_1500/compare.py#L437) · [Publication](../study_checks.py#L301-L331)

In a temporary results directory, populate the files listed by `pair_names(2)` and run the `compare.py --pair 2` entry point with synthetic Hermite fields. After a successful comparison, only the replacement `D1_D2.csv` and `D1_D2.npz` remained from that set. Publication removed the pair JSON, both study summaries, the supplemental shear CSV, three QoI images and `before_after.csv`. The embedded NPZ summary cannot by itself supply the pair JSON required for replay.

**Proposed patch and regression test.** Separate diagnostic output from official publication or archive the superseded evidence before replacing it. Keep obsolete reports out of the active results. Verify that the previous evidence remains recoverable and that any newly published pair includes the complete JSON, NPZ and CSV required for replay.

### BUG-048 Replay failure leaves a published PASS visible

**Patched in Redwood** · High · [Round 6 launcher](../redwood_1500/run_round6.ps1#L27-L30) · [Study publication](../redwood_1500/shear_average.py#L151) · [Independent audit](../redwood_1500/audit_round6.py#L66-L101)

The full launcher publishes the numerical decision before independent replay. In an isolated test, publish a synthetic passing study, then inject one cell-component discrepancy into the D1–D2 replay result. The audit exited with an error, which the launcher checks, but the published files remained byte-for-byte unchanged. A reader of `study.json` alone still sees PASS without any record of the replay failure.

**Proposed patch and regression test.** Have the launcher record numerical acceptance and independent replay status separately. Mark verification pending before replay and publish a verified PASS only after replay succeeds. Exercise successful, interrupted and discrepant replays. Retain the numerical evidence and ensure the saved status distinguishes all three outcomes.

Both tests used temporary artifacts. Neither establishes a failure of the published RC1 study.

## Additional initial findings

| Finding | Severity | Proposed correction | Status |
|---|---|---|---|
| Tagged Dirichlet conditions differ from effective tapered solver restraints (90 released Y restraints, 18 at Z=0; maximum released displacement 0.000738 in). | High | Export effective restraints and springs for visualization. | Unverified |
| Root pytest collection collisions between variant test modules. | High | Provide a reliable unified test command. | Round 2 root tests reportedly passed; full variant collection not independently confirmed. |
| Acceptance residual 100 times looser than advertised iteration target. | Medium | Align acceptance policy and documentation. | Unverified |
| Broken README PowerShell commands. | Medium | Correct and test commands. | Unverified |

## Patch provenance to reconcile locally

Previously listed workspace files: `HermiteHex64_Glenn_critical.patch`, `HermiteHex64_Glenn_round2.patch`, `HermiteHex64_Glenn_round3.patch`, `HermiteHex64_Glenn_round4.patch`. Archives: `archive/pre_critical_patch_20261227.zip`, `archive/pre_round2_20261227.zip`, `archive/pre_round3_20261227.zip`, `archive/pre_round4_20261227.zip`, `archive/pre_output_routing_20261227.zip`. Round 5 activation reported preserving prior sources with `.round4` suffix. These references are historical; their current existence and hashes were not checked.
