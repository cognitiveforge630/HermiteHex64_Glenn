# Final local release audit - 2026-12-29

Scope: Redwood 1,500 lbf tapered-support D1-YZ / D2 / D3, the shared validation and checkpoint readers, and the named regression tests for the remaining registered critical defects. This is a research release candidate, not structural certification or proof that the software contains no unknown defects. BUG-014 remains **CURRENTLY TAKE NO ACTION**; no support model, load, constitutive operator, stored field, stress sampling, threshold or checkpoint-compatibility source was changed during this final audit.

## Production evidence

The completed independent replay already saved the study as **FAIL / VERIFIED**, with `verified_pass: false`. The original result set was inspected read-only. Both pair stamps were recomputed against the current comparison sources and checkpoints, and both pair reports matched their archived file hashes and the pair records in the combined summary. Both common-grid archive hashes also matched. The derived QoI reporting fields agreed with the saved evidence. There was no new production CG solve or dense replay in this final closeout. A byte comparison with the supplied pre-audit ZIP also confirmed that the protected solver, checkpoint-compatibility, comparison, replay and QoI viewer sources were unchanged, and BUG-014's register row and full description were unchanged.

- [Original archived study summary](evidence/study_D1YZ_20261229.json) (byte-for-byte copy of the verified study JSON, SHA-256 and comparison-source/dependency record in the [manifest](evidence/D1YZ_20261229_manifest.json)).
- Original local run: `outputs/check-20261229-145442-056/redwood_1500/yz_refined`. Its saved checkpoints, JSON, NPZ, failed-cell CSV and both gzip common-grid archives remain local. The public JSON summary is not a substitute for those underlying files or a new independent replay.
- Pairwise scheduled coverage: 136,347,648 and 1,090,781,184 samples per component, respectively. Each fine beam cell contributes its 1,387 distinct one-sided locations. The stub is solved but excluded from these QoIs.
- Common scheduled primary QoIs: D1-D2 FAIL (2,536 YZ failures); D2-D3 PASS (zero failures). Common Gauss primary QoIs: D1-D2 FAIL (512 YZ failures); D2-D3 PASS (zero failures). Both common material screens PASS.
- Sampled material compliance for both pairs and both common grids: PASS. This is not an all-mode wood strength assessment.

| QoI | D1-D2 | D2-D3 | Both |
|---|---:|---:|---|
| Tension ZZ | PASS (0.6351%) | PASS (0.3219%) | PASS |
| Compression ZZ | PASS (0.6351%) | PASS (0.3219%) | PASS |
| Absolute YZ | PASS (1.9827%) | PASS (1.0339%) | PASS |
| Absolute XZ | FAIL (11.6770%) | FAIL (5.7745%) | FAIL |
| Resultant longitudinal shear | FAIL (11.6771%) | FAIL (5.7728%) | FAIL |
| Expanded interior, primary QoIs | FAIL (2.0733%) | PASS (1.0447%) | FAIL |

The pairwise rows use the 2% limit and 3 psi eligibility floor; both values must be tested if either reaches 3 psi. The legacy project screen includes the primary scheduled, expanded interior, material and common-grid checks; supplemental XZ and resultant convergence are separately reported. Neither an averaging result nor a material PASS can change a convergence FAIL.

## Regression verification

On the local Windows machine, a root `python -m pytest -q` run through `verify_local.ps1` initially reported **48 passed, 1 failed, 24 warnings** (213.99 s). Its only failed root test was the Redwood subprocess, reporting **70 passed, 1 failed, 48 warnings**. The failing test was `test_replay_and_live_revalidation`: an intentionally forged XZ report had one failure but zero eligible readings, and the newer reporting validator correctly rejected it earlier than the test expected. The test now explicitly checks that early rejection and additionally forges a structurally consistent supplemental summary and its derived QoI row, which must still be rejected by independent dense replay. No validation code or numerical decision was weakened.

After this test change and the companion-launcher change:
- `python -m pytest -q test_redwood_startup.py`: **3 passed**, 2.19 s.
- From `redwood_1500`, `python -m pytest -q test_repairs.py::test_replay_and_live_revalidation`: **1 passed**, 80.05 s.
- Additional targeted BUG-028 mask guard regression, `python -m pytest -q test_repairs.py::test_axial_eligibility_guard`: **3 passed**, 2.43 s (impossible overlap rejected, true sign reversal accepted as a failure, separate qualifying locations accepted).
- `python solve.py`: baseline planning completed for all three uniform tagged meshes, no production solves.
- Actual D1-YZ companion-generator smoke test: winding, connectivity, interface and VTK round trips PASS, 14,400 beam / 17,856 total cells, 20,979 original nodes. Generator creates and tags input, performs conforming Y and Z cuts using original cell IDs, and the unchanged solver reader accepts the resulting file. The local sibling had no resolvable Git HEAD; its tool source hashes are recorded in the manifest, not asserted to be the public revision.
- Dependency check: no broken requirements. Warnings above are the VTK/NumPy deprecation warning (not convergence defects).

The final Windows regression/preflight run on December 29 reported **49 passed, 24 warnings in 233.98 seconds**, followed by successful D1–D3 baseline planning and return to the PowerShell prompt. No new production solve was performed. The fresh D1-YZ launcher was smoke-tested for D1 only; fresh D2/D3 generation and a clean-venv installation/full solve from a new download were not executed. Confirm the downloadable companion has the recorded generator API before release. Existing D2/D3 tagged inputs passed planning and the completed saved-field production replay. No full-scale regeneration or repeat production solve is required to verify this closeout.

## Critical defect matrix

All 31 entries ranked Critical in the [canonical register](BUG_REGISTER.md) have reported or local patches. The following identifies targeted regression coverage in the suite, not a claim of an individually repeated historical reproduction or an independent engineering proof. The final configured root regression suite passed all 49 tests; the focused reruns described above also passed. Test paths abbreviated RW = `redwood_1500/`. The older register dates/status descriptions remain historical.

| ID | Patch/guard | Regression coverage |
|---|---|---|
| 001 | Pointwise failure cannot be cleared by averaging | RW/test_hex64.py::test_clamp_failure_cannot_pass |
| 002 | Exact sample coverage, sample positions and visit IDs | RW/test_hex64.py::test_same_count_wrong_location; test_one_omitted_reading_with_matching_totals |
| 003 | Invalidate dependent outputs on checkpoint replacement | test_release.py::test_checkpoint_dependencies; RW/test_followup.py::test_images_and_evidence |
| 004 | Checkpoint model/load provenance | test_release.py::test_checkpoint_format_and_model_drift; RW/test_repairs.py::test_viewers_reject_wrong_load |
| 005 | Reject missing or contradictory records | RW/test_hex64.py::test_missing_or_contradictory_evidence |
| 006 | Validate component operators and all stress columns | RW/test_hex64.py::test_material_operator_every_component; test_one_corrupt_batch_component |
| 007 | Reject invalid checkpoint formats and dtypes | test_release.py::test_checkpoint_format_and_model_drift |
| 008 | Exact boundary arithmetic | RW/test_hex64.py::test_round3_thresholds; RW/test_repairs.py::test_exact_threshold |
| 009 | Named material components independent of dictionary order | RW/test_hex64.py::test_round3_named_material_limits |
| 010 | Preserve evidence if rerun fails | RW/test_hex64.py::test_round3_preserve_evidence |
| 011 | Translation-invariant stress evaluation with stored coefficients | RW/test_hex64.py::test_round4_translation_and_material_limit |
| 012 | Exact 160 psi material limit | RW/test_hex64.py::test_round4_translation_and_material_limit; RW/test_followup.py::test_limit_side |
| 013 | Genuine tiny denominator and unbounded change | RW/test_hex64.py::test_round4_tiny_nonzero_denominator |
| 015 | Require eligible primary components | RW/test_repairs.py::test_missing_component |
| 016 | Reject incomplete uniform and non-nested refinement | RW/test_repairs.py::test_partial_refinement; RW/test_nested_refinement.py::test_non_nested_rejected |
| 019 | Transaction rollback on publication failure | RW/test_repairs.py::test_writer_lock_and_rollback |
| 020 | Serialize evidence publication and checkpoint replacement | RW/test_repairs.py::test_writer_lock_and_rollback |
| 022 | Independently reconstruct material peaks | RW/test_repairs.py::test_replay_and_live_revalidation |
| 024 | Redwood-specific viewer/model selection | RW/test_repairs.py::test_viewers_reject_wrong_load; test_early_rejection_of_invalid_mesh_selection |
| 027 | Reconcile contradictory failure evidence | RW/test_hex64.py::test_missing_or_contradictory_evidence |
| 028 | Check mutually exclusive axial tension/compression | RW/test_repairs.py::test_axial_eligibility_guard (new targeted test) |
| 030 | Contiguous elastic accumulation independent of input layout | RW/test_repairs.py::test_domain_and_force_layout |
| 032 | Scaled/equilibrium residual guard | RW/test_coverage.py::test_corner_stress_and_scaled_residual; test_round6.py::test_equilibrium_not_self_reported (provisional tolerance; calibration remains open) |
| 036 | Bind pair stamp to actual loaded sources | RW/test_repairs.py::test_axes_and_source_changes |
| 041 | Include all 1,387 scheduled locations in stress maps | RW/test_repairs.py::test_mixed_derivative_peak |
| 045 | Axis/fingerprint consistency | RW/test_repairs.py::test_axes_and_source_changes; test_changed_external_mesh_preserves_checkpoint |
| 049 | Fresh launcher accepts empty paths, refuses populated paths | test_redwood_startup.py::test_mesh_startup; companion D1 smoke test |
| 053 | Bound averaging decision, no false pointwise override | RW/test_followup.py::test_mean_sign_change; RW/test_coverage.py::test_mean_absolute_shear |
| 056 | Check sampled material exceedance on common grids and in both screens | RW/test_followup.py::test_common_material; RW/test_hex64.py::test_both_material_screens_required |
| 057 | Recompute supplemental shear and reject forged summaries | RW/test_followup.py::test_supplemental_tampering; RW/test_repairs.py::test_replay_and_live_revalidation; test_qoi_reporting.py |
| 059 | Test common Gauss points in both transitions | RW/test_followup.py::test_union_gauss; test_above_floor_gauss |

The historical [Round 6 report](ROUND6.md) uses its own BUG-017/018/019 numbering for full stored-field precision, checkpoint constraints/metadata/equilibrium and pre-narrowing connectivity. These are distinct from the identically numbered canonical register rows. The existing `test_round6.py` tests cover these Round 6 protections. No renumbering or deletion of history was performed. Other registered locally patched follow-ups retain their original reproductions and tests.

## Release and reproduction

Use the [root README](../README.md#reproduce-the-study) in the patched source distribution. Production meshes must be produced by the sibling generator; the launcher delegates generation, tagging and conforming subdivision to it. It preserves the same mesh dimensions, D1 intervals, file names, environment variable, load, support and comparison rules. The original checkpoint identity may differ from newly generated mesh IDs; reuse is allowed only when the existing checkpoint reader accepts it. Retain exact source bytes and mesh identities to replay old results. Do not alter report stamps or republish mismatched data. The current package does not include the large production checkpoints.

Before release, run from the patched workspace (with the uniform tagged inputs available):

~~~powershell
.\verify_local.ps1 -MeshRoot ..\FEMPyVistaUnstructuredGrid_Outputs
~~~

Review the final exit, then package source, documentation and tests; exclude outputs, caches and virtual environments. Do not publish or push until authorized. No new GitHub push was performed by this audit.
