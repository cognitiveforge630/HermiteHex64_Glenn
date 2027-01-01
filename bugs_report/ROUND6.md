# Round 6 critical patch — 2026-12-27

Scope: all five mesh readers and checkpoint loaders, shared precision code, Redwood verification launcher. No solver stiffness, loads, sampling grid, eligibility threshold, or tensor kernel changes.

| ID | Reproduction | Correction | Verification |
|---|---|---|---|
| BUG-017 | Synthetic stored field has 605 eligible shear failures; prior shortcut found zero | Remove both approximate affine and integrated-slope substitutions in precision rechecks; retain full stored Hermite field | Independent rational oracle agrees at all 1,387 locations; 605 eligible |
| BUG-018 | Rehashed checkpoint with displaced fixed DOF and zero iterations accepted | Positive iteration count, actual solver free-mask and reflection checks including center planes; version 2 loads recompute equilibrium residual | Synthetic metadata, constraints and equilibrium checks pass; production verification pending |
| BUG-019 | 4,294,969,309 narrowed to 2,013 | Validate integer type, shape, range and capacity before conversion in all five readers | 20 reader tests reject malformed IDs using a minimal VTK carrier; actual VTK integration pending |

Exact old/new source fingerprints are allowlisted solely for this validation-only transition. The previous legacy registry remains unchanged; old checkpoints must still match their registered digest and satisfy the new constraints. New-format checkpoints additionally require a fresh quarter-system residual calculation (may be expensive). Reports must be regenerated because shared precision source changed. No checkpoints are included or modified.

The previous Round 6 console log reported zero production discrepancies and valid original connectivity, clamp and reflection checks. That was a diagnostic run before this patch, not proof of patched production behavior.

Local verification: 24 targeted tests passed; Python compilation passed. PyVista is unavailable in the patch-building environment, so the full suite and production replay were not executed here. Older synthetic translation tests now avoid the exact threshold when testing invariance, because floating-point translation can alter stored coefficients; exact eligibility is separately tested with the rational oracle. The full suite must pass before publishing.

Run `redwood_1500/run_round6.ps1` for targeted tests; add `-Full -Workers 4` for the full suite, fresh comparisons and stored-field replay. No CG solves are launched. Four workers is a benchmark-based default, not a proven full-scale optimum.
