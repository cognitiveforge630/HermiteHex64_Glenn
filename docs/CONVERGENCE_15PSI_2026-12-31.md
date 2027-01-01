# Redwood D1-YZ / D2 / D3 — 15 psi sensitivity replay (2026-12-31)

**Disposition: qualified PASS for the five reported scheduled pointwise QoIs at a project-selected 15.0 psi component-specific eligibility floor and 2.0% maximum change, on both adjacent density pairs.** This is not a claim of convergence below 15 psi, a complete independent audit of every legacy grid, a pass of the experimental quintic-bearing branch, or NASA Glenn certification.

## Provenance and limitations

These values were transcribed from the study operator's PowerShell output for `C:\workspace\QuinticFast\redwood_1500\replay_sensitivity.ps1` using `-Workers 6 -BlasThreads 6` and `-Pair 2` and `-Pair 3` on 2026-12-31. The underlying JSON/NPZ checkpoints and failure masks are **not included in this repository** and have not been independently replayed from the published repository. The repo's published `redwood_1500/hex64.py` uses **cubic** spring stiffness, not the separate experimental quintic profile. Old 3 psi failure evidence remains authoritative for its own specified floor.

The printed console records successful D1/D2/D3 checkpoint shape, digest, constraint, and equilibrium checks, including D3 preconditioned residual 1.3632308475555489e-11. Stress recovery traversed every scheduled fine beam cell (98,304 and 786,432) and the additional Gauss loops; the pasted console does **not** independently state the acceptance status of every prior common-D3/adaptive-peak audit. This table is deliberately scoped to the five reported scheduled QoIs.

## Reported 15 psi pairwise outcomes

| Quantity of interest | D1-YZ → D2 | D2 → D3 | Both pairs |
|---|---:|---:|---|
| Tension ZZ | 0.6326755% PASS | 0.3205602% PASS | PASS |
| Compression ZZ | 0.6326755% PASS | 0.3205602% PASS | PASS |
| Absolute YZ shear | 1.4437630% PASS | 0.7587627% PASS | PASS |
| Absolute XZ shear | BELOW_FLOOR; 0 eligible | BELOW_FLOOR; 0 eligible | Not demonstrated |
| Resultant longitudinal shear | 1.7201748% PASS | 0.8998121% PASS | PASS |

Rule: a point is eligible for an individual component if `max(abs(coarse), abs(fine)) >= floor`; the two-sided component values are compared at the same physical point, with an uncapped relative change. No averaging. A zero-eligible-sample component is `BELOW_FLOOR`, **never a measured PASS**. The 15 psi limit is a changed acceptance criterion, not a reduction in the solver's numerical discrepancy.

## Sample eligibility at 15 psi

Scheduled samples per reported component: **136,347,648** for D1→D2 and **1,090,781,184** for D2→D3 (1,387 per fine beam cell).

| QoI | D1→D2 excluded | D2→D3 excluded |
|---|---:|---:|
| Tension ZZ | 79,426,506 | 635,524,654 |
| Compression ZZ | 79,426,506 | 635,524,654 |
| YZ shear | 12,903,312 | 103,074,516 |
| XZ shear | 136,347,648 (all) | 1,090,781,184 (all) |
| Resultant shear | 12,898,220 | 103,033,668 |

Largest excluded XZ stress: **4.5488468 psi** (D1→D2) and **4.6734871 psi** (D2→D3); this component is entirely below the 15 psi screen.

## Sensitivity of resultant shear

| Eligibility floor | D1→D2 | D2→D3 |
|---|---:|---:|
| 10.0 psi | 2.3808742% FAIL | 1.2697176% PASS |
| 12.5 psi | 1.9433999% PASS | 1.0267332% PASS |
| **15.0 psi** | **1.7201748% PASS** | **0.8998121% PASS** |
| 20.0 psi | 1.4052382% PASS | 0.7406557% PASS |

The previous 3 psi criterion gave failed XZ and resultant-shear convergence; preserve the original `bugs_report` audit and 3 psi artifacts unchanged. Averaging estimates are not acceptance evidence.

## Files generated on the study operator's Windows machine

```text
C:\workspace\QuinticFast\outputs\quintic\redwood_1500\yz_refined\sensitivity_10_12p5_15_20psi\D1_D2\D1_D2.json
C:\workspace\QuinticFast\outputs\quintic\redwood_1500\yz_refined\sensitivity_10_12p5_15_20psi\D2_D3\D2_D3.json
```

Recommended next publication step: attach the exact JSON, packed evidence and source/checkpoint digests, then run and document any legacy common-grid, adaptive-peak and independent audit checks under the *same* 15 psi rule before using an unqualified 'full PASS' designation.
