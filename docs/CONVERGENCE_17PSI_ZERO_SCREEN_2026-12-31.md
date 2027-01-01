# Redwood zero-screening denominator regularization — quintic saved-field experiment (2026-12-31)

**Disposition: REGULARIZED PAIRWISE PASS (experimental criterion, not original study verification).** The operator's local **quintic-bearing** D1-YZ, D2 and D3 checkpoints were replayed with a **0 psi stress-eligibility screening floor**, a **17 psi denominator reference scale**, and an independent **2%** bound for **all 16 reported stress quantities** on both adjacent mesh-density pairs. Both the full 1,387-point scheduled sample and 512-point Gauss sample per fine beam cell were checked. No pointwise failures were reported at this reference scale.

> [!IMPORTANT]
> This is a **modified mixed absolute/relative assessment**, not a claim that the original 3 psi unregularized or independent common-grid/adaptive audit passed. No finite element displacement, stress, bearing stiffness, or mesh was changed by the diagnostic. It is **not** NASA certification and does not establish structural safety.

## Definition and exact units

For the individual stress quantity `q` at the same physical point and element side, with coarse and fine values `q_c`, `q_f`, define

```text
E_17(q) = 100 * abs(q_f - q_c) / max(abs(q_c), 17.0 psi)
PASS iff E_17 <= 2.0%
```

There is **no screening**: all sampled values, including zero and near-zero stresses, participate. For `abs(q_c) < 17 psi`, the metric allows up to **0.34 psi absolute stress difference** (`0.02 * 17 psi`). **The 0.34 psi is an acceptance allowance at low coarse stress, NOT a claimed maximum absolute error across the beam.** For example, the recorded maximum ZZ tension difference in D1→D2 was approximately **3.356586 psi** at high stress and still met its relative criterion. Above 17 psi, the original 2% relative tolerance applies. Shear signed quantities use `abs(q_c)` in the denominator.

Regularization is a diagnostic choice selected *after inspecting convergence data*. The minimum observed denominator permitting these sampled pairwise checks was **16.103649771487106 psi**, controlled by D1→D2 XZ shear at the beam-side clamp. The chosen 17 psi value is **not** an independently calibrated material-error scale; investigate reference-scale sensitivity and external calibration before making stronger accuracy claims.

## Results — zero excluded samples

| Quantity of interest | D1-YZ → D2 (max of scheduled/Gauss) | D2 → D3 (max of scheduled/Gauss) |
|---|---:|---:|
| ZZ tension | 0.632676% PASS | 0.320560% PASS |
| ZZ compression | 0.632676% PASS | 0.320560% PASS |
| |YZ| shear | 1.373093% PASS | 0.720498% PASS |
| |XZ| shear | 1.894547% PASS | 0.964913% PASS |
| Resultant longitudinal shear | 1.894518% PASS | 0.964912% PASS |
| XX tension | 1.819975% PASS | 0.918122% PASS |
| XX compression | 1.819975% PASS | 0.918122% PASS |
| YY tension | 0.354912% PASS | 0.191137% PASS |
| YY compression | 0.354912% PASS | 0.191137% PASS |
| |XY| shear | 0.067286% PASS | 0.029582% PASS |
| Von Mises | 0.629149% PASS | 0.318642% PASS |
| Transverse principal compression | 1.819975% PASS | 0.918122% PASS |
| Transverse principal tension | 1.819975% PASS | 0.918122% PASS |
| Signed YZ | 1.373093% PASS | 0.720498% PASS |
| Signed XZ | 1.894547% PASS | 0.964913% PASS |
| Signed XY | 0.067286% PASS | 0.029582% PASS |

Each displayed value is the maximum across the **scheduled and Gauss** sampling loops for that density pair; unlike the previous 15 psi screen, **XZ shear was measured rather than classified BELOW_FLOOR**. Worst overall: D1→D2 **1.8945470319396596%** (XZ shear), D2→D3 **0.9649132604388952%** (XZ shear). The D1→D2 pair has **98,304 fine beam cells**; D2→D3 has **786,432**. Each 1,387-point scheduled loop covers **136,347,648** and **1,090,781,184** fine-cell-side sample locations respectively; each Gauss loop covers **50,331,648** and **402,653,184**.

## Clamp proximity and the nonregularized comparison

The first sampled beam layer includes points at **z = 0.0 inches** on the **beam side** of the clamped interface. Under the 17 psi regularized 2% metric, **all 16 QoIs passed at every evaluated point, including the z = 0.0 beam-side samples**; there is thus **no excluded clamp-distance band** in this sampled pairwise diagnostic. This statement does **not** prove a continuum bound between sample points, convergence in the stub, or agreement under a different bearing law.

By contrast, **zero-floor, unregularized relative convergence failed**, frequently due to exact or near-zero coarse values. Its last failed scheduled `z` coordinate was **12.0 inches** for multiple components; therefore **no positive clamp-distance cutoff can make every sampled point through the free end pass all 16 QoIs** under the strict unscreened, unregularized 2% relative rule. Do not report a successful unregularized clamp-distance band based solely on proximity to z=0.

## Provenance / reproducibility boundary

- Original diagnostic source SHA-256: `4b27e54fe7d1ba747d84a8315f4433f3a97f88132de7b1354e64590306a63775`.
- Checkpoint/compare pair stamps: D1→D2 `3775157a7fda85c6fef2b09b2b6a2fed32b05923743fb7f7e6719fb1e5a41ab6`; D2→D3 `64d7098b0fe2d3293708fa550528e63042a81ab13e1b2ffd20eab76d50ce2473`.
- Exact recorded run: `python -u .\\redwood_1500\\regularization_expanded.py --workers 20 --epsilon 17` in the operator's `C:\\workspace\\QuinticFast` source tree with `HEX64_NESTED=1`, `HEX64_MESH=refined`, and the tagged D1-YZ meshes. The run printed original D1/D2/D3 connectivity, deep-clamp and reflection checks passed.
- The **quintic smoothstep** bearing implementation is in the operator's separate experimental workspace. This repository's `main` presently uses **cubic** taper and its checkpoint identity differs; running the published diagnostic against `main`'s solver is **not** a valid replay of these quintic checkpoints. Never bypass validation. The source copy here is for preservation and installation into the compatible local quintic source checkout, not an assertion of plug-and-play reproducibility on `main`.
- Source file: [regularization_expanded.py](../experiments/quintic_regularization/regularization_expanded.py). Compact computed evidence: [summary_compact.json](evidence/regularization_17psi_zero_floor_compact.json); full operator-generated `summary.json` and packed `.gz` pointwise failure masks remain in the operator's local diagnostics directory. Compact evidence includes SHA-256 hashes of the packed masks and the checkpoint/compare stamps but **does not contain the masks**. Independent full audit, material compliance rerun, and publication of exact compatible input/checkpoint bytes remain separate work.

## Preservation of earlier studies

The earlier 15 psi qualified PASS (with XZ BELOW_FLOOR) is preserved unchanged at [CONVERGENCE_15PSI_2026-12-31.md](CONVERGENCE_15PSI_2026-12-31.md). The archived December 29 **3 psi independent FAIL** and its prior bug evidence remain unchanged in `bugs_report/`. The entire pre-regularization public `main` is preserved as branch `archive/pre-regularization-15psi-2026-12-31` at commit `e42e3339929f2ccf0029e2f1ca26c3babd8fbaec`. These distinct criteria must never be presented as interchangeable.
