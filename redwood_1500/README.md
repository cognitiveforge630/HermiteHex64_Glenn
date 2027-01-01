# Redwood 1,500 lbf tapered Hex64 study

See [Textbook-based convergence and targeted refinement](CONVERGENCE.md) for the saved-field failure locator and refinement plan.

Output paths are relative to [FEM_HEX64_OUTPUT_ROOT](../README.md#reproduce-the-study). Refined files are in `redwood_1500/yz_refined`.

For a new D1-YZ study, follow the [root README](../README.md#reproduce-the-study), including the companion mesh generator and staged replay. The historical uniform launcher below stops before D3 on a failing first pair; it is not the full three-density reproduction workflow.

From this directory in PowerShell run

    .\run_study.ps1 -Through 3 -Threads 20 -Every 10

The launcher uses the same refined VTK meshes, FEM_MICROMESH_ROOT, one-inch bilateral Y taper, gravity (0.0174 lbf/in^3) and parabolic tip traction profile as ../tapered. Only the end force changes from 7,000 to 1,500 lbf. The previous D2 sampled peak of 2,519.81 psi scales to about 540 psi as a planning estimate. Gravity stays fixed. Only verified 1,500 lbf fields for this support model can be reused. Restart the command to validate and reuse completed densities. No resume within an iteration. D3 is large (about 34 GiB estimated working budget, actual peak may differ).

## Reading results

See redwood_1500/yz_refined/D1_D2.json and D2_D3.json. The launcher stops before D3 if the first pair misses either screen. study.json combines both pairs. Both passed and qoi_pass require zero eligible pointwise failures in all three components, including the clamp. within_references checks sampled stresses independently. Both must pass for both pairs. Run python view_psi.py --level 2 for element maxima over all 1,387 scheduled samples. Values between samples can exceed these maxima.

Every fine beam cell contributes 1,387 one-sided samples including all Hermite supports. Retain both values if either magnitude reaches 3 psi. At most 2% relative change from the coarser value is accepted. One failure anywhere fails the pair. D1-volume absolute shear averages are diagnostic. The integration compares six and eight Gauss points per axis and subdivides suspect cells using Bernstein bounds. A cell that exceeds the 256-split budget without reaching 0.0001 psi accuracy makes its volume unresolved. Check the resolution flags before using a mean. They never change acceptance. The NPZ retains packed failure bits and the CSV lists failed element IDs.

The independent calculation checks XX, YY, ZZ, XY, YZ and XZ at each sample on both sides before the material screen. Keep the pair JSON, NPZ and failed-cell CSV together. Even a passing pair requires the CSV header. The final check reloads the three fields, reconciles the point counts and failure bits, and compares the saved peaks against the project references. A missing or inconsistent file invalidates the report.

For stage-by-stage replay without a new solve, prefer the [root README commands](../README.md#local-verification). The older commands below refresh both comparisons and can be expensive. Older comparison stamps are invalid after the coverage patch.

    python shear_average.py --pair 2
    python shear_average.py --pair 3

## Additional validation in the follow-up revision

The earlier published results predate these checks. The December 29 D1-YZ replay is complete (FAIL / VERIFIED; material PASS). See the [final audit](../bugs_report/FINAL_AUDIT.md). Preserve historical evidence separately. Residual-tolerance calibration and continuous maximum bounds remain open.

- Solver saves and checkpoint loads require both the ordinary and preconditioned relative residuals to be at most 1e-8. The preconditioned threshold is provisional. An exception leaves the previous checkpoint in place.
- Each pair retains the original 1,387-location results. Its overall status also requires the `interior` check. This checks 8 × 8 × 8 Gauss points per fine beam cell and refines around the strongest observed change and each rated material peak for seven steps. This search can miss other extrema. The original viewer and pair CSV still describe the scheduled samples only.
- The combined study also checks both successive changes at every one-sided D3 scheduled point. A component reaching 3 psi on any level activates both comparisons. Zero to zero counts as unchanged. Zero to positive counts as infinite. A change above 2% fails. Read the overall `status` in `study.json` even when both individual pair reports pass.
- Keep `common_d3.gz` with the study. Each record contains a little-endian int64 D3 element ID followed by three sets of three 174-byte packed bit arrays. The sets are eligibility, D1–D2 failures and D2–D3 failures. Each uses the tension, compression and shear order and the original sample order with high bit first. Replay checks the records, digest and summary. The new calculations increase runtime and storage.

## Reading new results

Each required component needs eligible samples in each pair. A missing component yields `INSUFFICIENT_DATA` when the other checks pass. Failed or insufficient comparisons exit with code 2. The failure CSV includes explicit flags and round-trip percentages. Standalone `compare.py` writes to `diagnostics/` and leaves the official pair files intact.

The `supplemental_shear` section records signed YZ changes and reversals, absolute XZ changes and longitudinal resultant changes at the same samples in double precision. These diagnostics have their own counts and decisions. The three original acceptance components and the independent material limits remain in force. Each pair now reports `qoi_results` for `tension_zz`, `compression_zz`, `shear_yz` (absolute), `shear_xz` (absolute), `resultant_shear`, and `expanded_interior`. The expanded-interior status uses only the worst primary QoI change, not its material peak flags. A screen with no eligible samples reports `INSUFFICIENT_DATA`; an eligible change over 2% reports `FAIL`. The combined study lists each pair and `both_transitions` per QoI. `common_validation` separates common-D3 scheduled and Gauss convergence from material compliance; `material_compliance` reports rated stress checks independently. The legacy keys and exit codes retain their original project screen scope (`status_scope`); supplemental convergence does not change that legacy decision. The existing PyVista convergence maps label the individual scheduled primary QoI result, not the overall study or common-grid result. Stress-only images are not convergence maps.

In `study.json`, `status` is the numerical screen. Check `verified_pass` for a replay-confirmed PASS. New results start with `verification` set to `PENDING`. Run `python audit_round6.py --full` from this directory with all three checkpoints present. Replay records `RUNNING`, then `VERIFIED` or `FAILED`. A hard interruption can leave `RUNNING` with `verified_pass` false. Replay recomputes the original QoIs, reported maximum readings, supplemental shear summaries, expanded interior and material peaks; it reconciles the six individual statuses and the combined study reporting with that evidence. This verifies scheduled samples and searches only, not continuous extrema. Existing checkpoints are unchanged; pre-patch pair reports must be regenerated because the comparison source stamp changed.

The solver and Round 6 launcher use the same output directory. Set `FEM_HEX64_OUTPUT_ROOT` to the absolute parent of `redwood_1500` for external results. Otherwise the root defaults to the repository's `outputs` directory. Refresh both pair reports after updating source files. Keep a separate copy of historical outputs.

## Material screen

[Project README](https://github.com/cognitiveforge630/HermiteStructural) and [Redwood Select Structural dimension lumber table](https://getredwood.com/wp-content/uploads/2024/07/2022-Structural-Design-Values.pdf). Unadjusted references in psi. Z is parallel to grain. Compare tensile ZZ to 625 and compressive ZZ to 1,100, using the lower tension value even in bending. Compare resultant longitudinal shear sqrt(YZ^2 + XZ^2) to 160 and transverse principal compression to 425. No averaging or noise floor applies to these sampled beam peaks. The stub is excluded. Transverse principal tension is reported without a design rating. Von Mises is visualization only. The study does not establish structural safety, connection capacity, adjusted design values, or NASA certification.

## Round 3 isolated verification

Run from the workspace root in PowerShell.

    python -u .\redwood_1500\audit_round3.py

The command runs the root tests and planning preflight, copies the three verified refined checkpoints to an isolated audit folder and recomputes both pairs without launching a solve. Allow about 7 GiB of free disk space. The final line identifies summary.txt. A preflight failure has details in preflight.log. The observer reports raw disagreements before the precision recheck and counts changes in eligibility and failure decisions after rechecking. Raw disagreements alone do not indicate a final failure.

The comparison resolves readings near either cutoff without widening the limits. Tensile ZZ, compressive ZZ, resultant longitudinal shear and transverse principal compression are matched by name. Publication of each pair waits for successful calculations and validation. On the D3 command, validation of the combined study precedes publication. A complete numerical FAIL is published. A standalone revalidation that finds inconsistent evidence archives an existing study.json as study.invalid-<id>.json.

## Round 4 verification

From the workspace root run the small synthetic cases or the full isolated check.

    python .\redwood_1500\audit_round4.py
    python -u .\redwood_1500\audit_round4.py --full

The full command reuses the Round 3 runner and its round3-* folder naming. It runs the regression suite and mesh preflight, copies D1 through D3, checks both pairs, and prints the path to summary.txt. It never starts CG. Allow approximately 7 GiB of spare disk space. The translation probe adds 0.001 inch to Y displacements on temporary copies at precision candidates only. Any changed eligibility or failure decision warrants investigation. A tiny positive denominator can be genuine and is reported separately from exact zero.

The material screen rechecks samples near any of the four strength references on both sides before selecting peaks. It uses the original element and physical sample coordinates. The recheck window selects work only. The numerical limits do not change. Stored float64 inputs cannot recover displacement differences already lost to rounding.

## Round 5 verification

After the Round 4 runner prints its final Share line, run this from the workspace root.

    .\redwood_1500\run_round5.ps1 -Replay

The launcher checks for the existing refined checkpoints under FEM_HEX64_OUTPUT_ROOT,
activates the staged files, runs the root tests and mesh plan, then regenerates both
comparisons together. It never starts CG. The previous comparison reports are
replaced on successful publication, including a complete numerical FAIL. Round 4
audit evidence stays in its isolated folder. Its stamps belong to the prior code.

Every new comparison checks eligibility and failure decisions against the separate
reference stress evaluation. Both use the shared precision recheck. The NPZ stores
eligible_bits and failed_bits in the same cell, component and point order. The
optional -Replay step rereads the new results and checks those locations against
the checkpoint fields. To repeat only that step, run

    python -u .\redwood_1500\audit_round5.py "$env:FEM_HEX64_OUTPUT_ROOT\redwood_1500\yz_refined" --full

The Round 4 material diagnostic now counts each near-limit batch peak once per
side and rated component, accumulated over the pair.

### Performance options

The Round 5 PowerShell launcher uses six independent batches by default. Set
`-Workers 1` through `-Workers 22` to change concurrency, or `-Workers 0` for the
dense implementation. Run this after Round 4 to time the kernels without
replacing comparison results. This activates the staged source files first.

    .\redwood_1500\run_round5.ps1 -BenchmarkOnly

The benchmark uses up to 4,096 D2 cells selected from one geometry group.
It checks every eligibility and failure bit against the dense calculation
and compares the maximum percentages and material peaks. It excludes file
loading, operator setup, publication and the optional separate replay.
It cannot establish convergence or predict the total runtime reliably.

The tensor implementation evaluates the 11 cubed grid and the 56 extra
supports in double precision. Its two stress evaluations use different
line bases, opposite contraction orders and separate gathers. It reuses
line factors within each geometry group and the dense fine operator across
successive matching widths. Each worker uses single-thread BLAS. Only the
coordinator accumulates parent visits and material peaks. The Numba material
check runs without fast math and falls back to the original high-precision
path for near-limit batches. No sample decisions are cached between runs.

The stress-loop ETA excludes subsequent validation, shear diagnostics and
the optional dense replay. If the refresh succeeds and the replay is
interrupted, rerun only the replay command above.

### Staged replay and common-grid workers

Use the root `verify_local.ps1 -Replay -Stage Pairs`, then `-ResumeRoot <printed-output-root> -Stage Common`, then `-Stage Audit` with the same `-ResumeRoot`. `-Stage D2D3` resumes after a completed D1-D2 pair. Completed pair transactions survive an interrupted common-grid calculation; combined status is published only after both common grids pass integrity checks (a complete numerical FAIL is valid evidence). The legacy `shear_average.py --refresh` remains supported; `--pair 2 --pairs-only` and `--pair 3 --pairs-only` publish separately, and `--finalize` validates both before building the common evidence. `--workers` now also controls ordered common-grid batches. Replay still independently checks every dense pair sample and recomputes both common grids. No sample or material limit is skipped. Changes to comparison source invalidate previous comparison evidence, not compatible solver checkpoints.
