# Chronological bug register

All entries were discovered on 2026-12-27; exact times unavailable. Corrective actions below summarize reported patch intent; implementation details require review of the original diffs.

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
| BUG-014 | Follow-up | High | [Mesh-dependent clamp transition](#bug-014-mesh-dependent-clamp-transition) in the Redwood study may affect convergence. | Compare against a fixed interface at Z = −1 in. | **UNPATCHED**. Support positions reproduced. QoI impact unknown. |
| BUG-015 | Follow-up | Critical | [PASS with zero eligible samples](#bug-015-pass-with-zero-eligible-samples) | Require eligible samples for each required QoI in both pairs. | **UNPATCHED**. Reproduced with synthetic archives. |
| BUG-016 | Follow-up | Critical | [Incomplete uniform refinement](#bug-016-incomplete-uniform-refinement) | Verify beam subdivisions for the uniform study. | **UNPATCHED**. Reproduced in parent validation. |
| BUG-017 | Follow-up | High | [Rounding at the 2% limit](#bug-017-rounding-at-the-2-limit) | Preserve exact arithmetic through the decision. | **UNPATCHED**. Both decision reversals reproduced. |
| BUG-018 | Follow-up | High | [Inconsistent viewer evidence](#bug-018-inconsistent-viewer-evidence) | Validate complete pair evidence before rendering. | **UNPATCHED**. Reproduced in viewer input checks. |
| BUG-019 | Follow-up | Critical | [Evidence loss on failed checkpoint replacement](#bug-019-evidence-loss-on-failed-checkpoint-replacement) | Restore the checkpoint and its evidence together on failure. | **UNPATCHED**. Reproduced with a simulated permission error. |
| BUG-020 | Follow-up | Critical | [Stale PASS after concurrent checkpoint replacement](#bug-020-stale-pass-after-concurrent-checkpoint-replacement) | Lock final verification, publication and checkpoint replacement across processes. | **UNPATCHED**. Reproduced with a controlled sequence of operations. |
| BUG-021 | Follow-up | High | [Failed convergence returns exit code zero](#bug-021-failed-convergence-returns-exit-code-zero) | Return a distinct nonzero code for a failed study decision. | **UNPATCHED**. Reproduced with simulated comparison failures. |
| BUG-022 | Follow-up | Critical | [Replay misses understated material peaks](#bug-022-replay-misses-understated-material-peaks) | Recompute all material peaks and rated decisions from the fields. | **UNPATCHED**. Reproduced in synthetic pair replay. |
| BUG-023 | Follow-up | High | [Replay accepts an incorrect maximum location](#bug-023-replay-accepts-an-incorrect-maximum-location) | Verify the stored readings and percentage at the reported point. | **UNPATCHED**. Reproduced in synthetic pair replay. |

### BUG-014 Mesh-dependent clamp transition

**UNPATCHED** · 2026-12-27 · [Redwood support mask](../redwood_1500/hex64.py#L77-L81)

The documented `z < -1` rule leaves the support plane at Z = −1 in free of Dirichlet constraints. If the entire stub below that plane is intended to remain immobile, the final element below it can still deform. Its transition width changes with refinement.

To reproduce, apply `support()` and `free_mask()` to uniform stub grids from −3 to 0 in with 12, 24 and 48 elements. The last fully fixed support lies at −1.083333, −1.041667 and −1.020833 in respectively. The first free plane stays at −1 in.

Confirm the intended restraint, then compare D1–D3 against a separate run fixing through Z = −1 in with consistent preconditioner and validation changes. Keep the springs and loads unchanged. Check reactions and pointwise QoI changes, especially D1 → D2 shear (1.929689% against 2%). The effect on the published PASS has not been established.
| R5-A | 5 | Critical audit finding | Missing or misplaced eligible readings could evade evidence checks. | Packed eligibility masks and digest evidence. | Patch reported; digests present in both replay reports; independent full mask replay not confirmed. |
| R5-B | 5 | Critical audit finding | Material proximity accumulation defect. | Correct accumulation of near-limit material evidence. | Patch reported; both material screens passed; targeted edge-case evidence not supplied. |
| R5-C | 5 | Audit finding | Stale report regeneration needed strengthening. | Prepare regeneration of stale reports. | Patch reported; targeted stale-report test not supplied. |

R5-A/B/C are local register labels, not asserted original bug numbers. Exact source paths for rounds 2–5 are not available in the recovered summaries.

### BUG-015 PASS with zero eligible samples

**UNPATCHED** · [Comparison code](../redwood_1500/compare.py)

For both density pairs, supply synthetic one-cell archives with all 1,387 samples per component below the 3 psi floor, empty eligibility and failure masks, zero maxima and matching summaries and hashes. Both `validate_pair()` calls returned true and `study_status()` returned PASS. Return INSUFFICIENT_DATA when any required QoI has no eligible samples in either pair.

### BUG-016 Incomplete uniform refinement

**UNPATCHED** · [Mesh reader](../redwood_1500/mesh.py)

Starting from D1, add symmetric X and Y subdivisions near the outer faces and add Z subdivisions only inside the stub. Repeat once. `parents()` accepted both grids even though 8,640 of 12,288 and then 12,288 of 16,320 beam parents remained unsplit. For the uniform study, verify eight children per beam parent, half widths on each axis and conserved volume. Keep adaptive refinement rules separate.

### BUG-017 Rounding at the 2% limit

**UNPATCHED** · [Precision checks](../study_checks.py) · [Percentage screen](../redwood_1500/compare.py)

At the origin, set only the physical Z derivative of Y displacement to the values below. Use the Redwood shear modulus of 84,700 psi. Run `resolve_thresholds()` followed by `screen()`. Converting exact stresses back to floats before the decision reverses these borderline results.

| Coarse derivative | Fine derivative | Exact decision from stored DOFs | Observed |
|---:|---:|---|---|
| 3.58913813459268e-05 | 3.6609208972845336e-05 | FAIL | PASS |
| 3.553719008264463e-05 | 3.624793388429752e-05 | PASS | FAIL |

For eligible magnitudes with positive coarse value a and fine value b, evaluate `50 * abs(b - a) <= a` using exact arithmetic before rounding for display.

### BUG-018 Inconsistent viewer evidence

**UNPATCHED** · [QoI viewer](../redwood_1500/view_qoi.py)

With checkpoint loading and the pair stamp stubbed for an isolated test, supply matching beam IDs and stamp, zero counts and maxima, and nonzero failure bits. The input checks in `maps()` accepted the contradiction. Run the full pair validator before displaying or saving maps and reject inconsistent evidence.

These four isolated tests do not establish that the published D1–D3 results are incorrect.

### BUG-019 Evidence loss on failed checkpoint replacement

**UNPATCHED** · [Checkpoint save](../redwood_1500/solve.py#L115-L116) · Related to BUG-010

In a temporary results directory, create an existing D2 checkpoint, both pair JSON files, study.json and a D2 shear image. Simulate a permission error on the final replacement after `invalidate_checkpoint()`. The old checkpoint survived, but both pair reports, the study summary and the image were deleted. Back up affected files and verify that a failed save restores the complete prior state.

### BUG-020 Stale PASS after concurrent checkpoint replacement

**UNPATCHED** · [Report publication](../study_checks.py#L301)

Stage a PASS for the old D2 checkpoint. After the final input check but before publication, invalidate the old evidence and replace D2. Completing publication left the old PASS alongside the new checkpoint in a synthetic test. Use one cross-process lock for all writers to the results directory. Recheck input fingerprints while holding the lock and keep it through publication. Confirm that a changed checkpoint prevents publication of the stale report.

### BUG-021 Failed convergence returns exit code zero

**UNPATCHED** · [Comparison CLI](../redwood_1500/compare.py#L437) · [Pair runner](../redwood_1500/shear_average.py#L158)

With simulated failed pair results, the three-level comparison printed `FAIL` and exited with code 0. Automation relying on exit status alone can mistake that for a passing study. Review also found that standalone `shear_average.py --pair 2` skips the final status decision. The PowerShell launcher separately checks the pair JSON. Return a distinct nonzero code for a failed QoI or material screen and test both single-pair and full-study commands.

### BUG-022 Replay misses understated material peaks

**UNPATCHED** · [Pair replay](../redwood_1500/audit_round5.py) · [Round 6 caller](../redwood_1500/audit_round6.py) · [Evidence checks](../study_checks.py)

The pair replay recomputes ZZ and YZ for convergence. It can miss an incorrect material decision because longitudinal shear also depends on XZ.

In a synthetic one-parent, eight-child comparison, set XZ shear to 200 psi and vary fine YZ shear from 10 to 10.10 psi. The primary comparison correctly computed a fine resultant peak of 200.2549 psi, above the 160 psi reference. Replace both reported resultant peaks with 11 psi, set the material decision to passing and update the embedded summary and file hashes consistently. Full pair replay reported zero discrepancies across 11,096 samples per component.

Recompute all six stress components on both meshes. Compare the five derived material peaks against the saved values and independently verify each rated decision. Keep transverse principal tension unrated. The regression should reject the altered evidence even when the pointwise convergence screen passes.

### BUG-023 Replay accepts an incorrect maximum location

**UNPATCHED** · [Pair replay](../redwood_1500/audit_round5.py) · [Evidence checks](../study_checks.py)

In a separate run of the synthetic comparison, the maximum YZ change was 1% at (0.05, 0.05, 1.00) in, from 10.00 to 10.10 psi. Change the stored sample index and coordinates to (0, 0, 0.50) in and the readings to 10.00 and 10.05 psi. Retain the 1% maximum and reconcile the embedded summary and hashes. Full pair replay reported zero discrepancies even though the selected point changed by only 0.5%.

Recompute the one-sided readings at the saved element and sample index. Verify the coordinates, both readings, eligibility and percentage against the replayed maximum. Accept any eligible point tied for that maximum.

Both findings concern synthetic evidence checks. Neither establishes an error in the published D1–D3 results.

## Additional initial findings

| Finding | Severity | Proposed correction | Status |
|---|---|---|---|
| Tagged Dirichlet conditions differ from effective tapered solver restraints (90 released Y restraints, 18 at Z=0; maximum released displacement 0.000738 in). | High | Export effective restraints and springs for visualization. | Unverified |
| Root pytest collection collisions between variant test modules. | High | Provide a reliable unified test command. | Round 2 root tests reportedly passed; full variant collection not independently confirmed. |
| Acceptance residual 100 times looser than advertised iteration target. | Medium | Align acceptance policy and documentation. | Unverified |
| Broken README PowerShell commands. | Medium | Correct and test commands. | Unverified |

## Patch provenance to reconcile locally

Previously listed workspace files: `HermiteHex64_Glenn_critical.patch`, `HermiteHex64_Glenn_round2.patch`, `HermiteHex64_Glenn_round3.patch`, `HermiteHex64_Glenn_round4.patch`. Archives: `archive/pre_critical_patch_20261227.zip`, `archive/pre_round2_20261227.zip`, `archive/pre_round3_20261227.zip`, `archive/pre_round4_20261227.zip`, `archive/pre_output_routing_20261227.zip`. Round 5 activation reported preserving prior sources with `.round4` suffix. These references are historical; their current existence and hashes were not checked.
