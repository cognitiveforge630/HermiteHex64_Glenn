# HermiteHex64_Glenn

**Redwood cantilever · 1,500 lbf · Quintic spring taper**

**All 16 stress quantities passed the regularized 2% test on both mesh transitions.** The recorded replay checked every scheduled and Gauss sample on the beam, including the beam side of the clamp at z = 0. No low-stress samples were excluded.

| Mesh transition | Largest regularized change | Governing component | Failed samples |
|---|---:|---|---:|
| D1-YZ → D2 | 1.894547% | XZ shear | 0 |
| D2 → D3 | 0.964913% | XZ shear | 0 |

[Reproduce the study](#reproduce-the-study) · [Quintic springs](#quintic-springs) · [All 16 results](#convergence) · [Signed XY shear](#signed-xy-shear)

For each stress quantity in psi, the test is `100 × |fine − coarse| / max(|coarse|, 17) ≤ 2`. It compares values at the same physical point on the same element side. Below 17 psi in magnitude, the allowed difference is **0.34 psi**. Above 17 psi it is **2% of the coarse magnitude**. Regularization changes only this comparison. It leaves the computed stresses unchanged.

> [!IMPORTANT]
> The 17 psi reference was chosen after examining the data. The PASS applies to sampled pairwise convergence under that rule. It establishes neither a bound between samples nor structural safety. This is experimental research without NASA certification. The [recorded evidence](docs/evidence/regularization_17psi_zero_floor_compact.json) comes from a local replay. A complete fresh solve from this branch still needs independent confirmation.

## Reproduce the study

Use Git, 64-bit Python with pip and Windows PowerShell 5.1. [Download this branch](https://github.com/cognitiveforge630/HermiteHex64_Glenn/archive/refs/heads/perf/mesh-generation.zip) and open PowerShell in the extracted folder containing `run_regularized.py`, or clone it first.

~~~powershell
git clone --branch perf/mesh-generation https://github.com/cognitiveforge630/HermiteHex64_Glenn.git Redwood
if ($LASTEXITCODE) { throw "Clone failed" }
Set-Location .\Redwood
~~~

D3 needs about 34 GiB of available RAM for the estimated solver working set. Allow additional memory for the OS and comparisons, tens of GiB of disk and potentially many hours. A 64 GiB machine is a reasonable starting point.

~~~powershell
python -m venv .venv
if ($LASTEXITCODE) { throw "Environment setup failed" }
$py = ".\.venv\Scripts\python.exe"
& $py -m pip install -r requirements.txt
if ($LASTEXITCODE) { throw "Dependency installation failed" }
& $py -m pip check
if ($LASTEXITCODE) { throw "Dependency check failed" }
& $py -u .\run_regularized.py run --threads 8 --workers 6
if ($LASTEXITCODE) { throw "Study incomplete or outside tolerance. Inspect the output above." }
~~~

The [runner](run_regularized.py) checks out the [mesh generator](https://github.com/cognitiveforge630/FEMPyVistaUnstructuredGrid/tree/ecf9242107489ae5ee72fb08c0f7cc43a738ef90) inside `outputs/regularized_mesh_perf`, creates and checks the tagged meshes, solves D1-YZ, D2 and D3, then runs the [pointwise comparison](experiments/quintic_regularization/regularization_expanded.py). It sets the mesh and output paths itself. No previous checkpoint or separate working directory is required.

| Command after installation | What it does |
|---|---|
| `& $py -u .\run_regularized.py meshes --through 3` | Mesh-only benchmark; no solve or stress replay. Use `--through 1` or `2` for incremental generation. |
| `& $py -u .\run_regularized.py plan` | Generate meshes and print model sizes without solving. Use in place of `run`, then use `resume`. |
| `& $py -u .\run_regularized.py resume` | Validate completed checkpoints, solve missing levels and compare. Requires all three meshes. |
| `& $py -u .\run_regularized.py replay` | Compare three existing compatible checkpoints without solving. |
| `& $py -u .\run_regularized.py xy` | Open the signed D3 XY view after the solve. Close the window to finish exporting. |

Use the same `--root` directory for every stage. This development branch defaults to the new `outputs/regularized_mesh_perf` directory, leaving the published-study outputs untouched. Completed mesh densities are reused only after verifying their completion records, exact SHA-256 file identity, generator revision, recipe and mesh/nesting checks. Interrupted staging folders are retained; rerunning generates only missing densities. Files without a valid completion record are never overwritten or automatically adopted. Choose a new root for legacy or incompatible meshes. Keep sources and meshes unchanged when resuming. See the [mesh performance audit and Windows benchmark commands](docs/MESH_PERFORMANCE.md).

**Check the result.** Look for `Regularized pairwise PASS: all 64 checks within 2%` and review the printed maximum difference from the recorded percentages. A run can meet the criterion while differing numerically from the reference. The printed report directory contains `summary.json`, `summary.csv` and packed masks. Filter the CSV to `floor_psi=0` and `scale_psi=17`. Each of the 64 rows must have `eligible=samples`, `failed=0` and `peak_pct ≤ 2`. Save the report and dependency versions with the revision used.

## Quintic springs

The cantilever spans X = 0–4, Y = 0–8 and Z = 0–12 inches. The stub extends to Z = −3 inches. The [solver](redwood_1500/solve.py) uses matrix-free preconditioned conjugate gradients and quarter symmetry. Each tensor-product Hermite brick has 64 supports with 24 displacement and derivative unknowns per support. [Orthotropic Redwood](redwood_1500/hex64.py) has grain along Z, gravity at 0.0174 lbf/in³ and a downward parabolic tip load totaling 1,500 lbf.

The stub is fully fixed below z = −1 in. Over the last inch of the stub, bilateral distributed springs act in Y on the y = 0 and y = 8 in faces. The [Redwood solver](redwood_1500/hex64.py) uses **quintic smoothstep** with ten-point Gauss integration along z.

$$
t = -z/(1\\,\\mathrm{in}), \\qquad k(z) = 97{,}900\\,(10t^3-15t^4+6t^5)\\,\\mathrm{lbf/in^3}, \\quad -1\\,\\mathrm{in} \\le z \\le 0
$$

Stiffness drops from 97,900 lbf/in³ at z = −1 in to zero at the beam root. Both slope and curvature vanish at each end. The checkpoint identity includes the taper profile.

## Signed XY shear

![PyVista 3D signed XY shear stress (tau_xy equals tau_yx), D3, PSI, 50 percent translucent facets and wireframe support](docs/images/d1yz/D3_shear_xy_signed_quintic_50pct.webp)

The D3 PyVista image shows signed transverse shear from **−0.305864 to +0.305864 psi** at **50% facet opacity**. Each of the 786,432 beam cells contributes its largest sampled absolute XY shear with its sign retained. Exterior facets display those cell values. The wireframe marks the stub.

## Convergence

Every fine beam cell contributes **1,387 scheduled locations and 512 Gauss points**. Both grids must pass independently. The stress pairs below show the location of greatest regularized change in each transition. The maximum absolute difference can occur elsewhere.

| Quantity of interest | D1-YZ → D2 stress (psi) | D1→D2 max Δ (psi) | D1→D2 max change | D2 → D3 stress (psi) | D2→D3 max Δ (psi) | D2→D3 max change |
|---|---:|---:|---:|---:|---:|---:|
| ZZ tension | 530.538316 → 533.894902 | 3.356586 | 0.632676% PASS | 533.005755 → 534.714360 | 1.711056 | 0.320560% PASS |
| ZZ compression | 530.538316 → 533.894902 | 3.356586 | 0.632676% PASS | 533.005755 → 534.714360 | 1.711056 | 0.320560% PASS |
| Absolute YZ shear | 16.965400 → 17.198825 | 0.293944 | 1.373093% PASS | 16.990344 → 17.112828 | 0.154160 | 0.720498% PASS |
| Absolute XZ shear | 3.103700 → 3.425773 | 0.322073 | 1.894547% PASS | 3.198262 → 3.362297 | 0.164035 | 0.964913% PASS |
| Resultant longitudinal shear | 3.103705 → 3.425774 | 0.322068 | 1.894518% PASS | 3.198262 → 3.362297 | 0.164035 | 0.964912% PASS |
| XX tension | 6.726121 → 7.035516 | 0.309396 | 1.819975% PASS | 6.865732 → 7.021813 | 0.156081 | 0.918122% PASS |
| XX compression | 6.726121 → 7.035516 | 0.309396 | 1.819975% PASS | 6.865732 → 7.021813 | 0.156081 | 0.918122% PASS |
| YY tension | 5.582966 → 5.643301 | 0.060335 | 0.354912% PASS | 5.849951 → 5.882444 | 0.032493 | 0.191137% PASS |
| YY compression | 5.582966 → 5.643301 | 0.060335 | 0.354912% PASS | 5.849951 → 5.882444 | 0.032493 | 0.191137% PASS |
| Absolute XY shear | 0.017534 → 0.006095 | 0.011439 | 0.067286% PASS | 0.006732 → 0.001703 | 0.005029 | 0.029582% PASS |
| Von Mises | 528.839414 → 532.166601 | 3.332260 | 0.629149% PASS | 532.166601 → 533.862308 | 1.698519 | 0.318642% PASS |
| Transverse principal compression | 6.726121 → 7.035516 | 0.309396 | 1.819975% PASS | 6.865732 → 7.021813 | 0.156081 | 0.918122% PASS |
| Transverse principal tension | 6.726121 → 7.035516 | 0.309396 | 1.819975% PASS | 6.865732 → 7.021813 | 0.156081 | 0.918122% PASS |
| Signed YZ | -16.965400 → -17.198825 | 0.293944 | 1.373093% PASS | -16.990344 → -17.112828 | 0.154160 | 0.720498% PASS |
| Signed XZ | 3.103700 → 3.425773 | 0.322073 | 1.894547% PASS | -3.198262 → -3.362297 | 0.164035 | 0.964913% PASS |
| Signed XY | -0.017534 → -0.006095 | 0.011439 | 0.067286% PASS | -0.006732 → -0.001703 | 0.005029 | 0.029582% PASS |


[Method and provenance](docs/CONVERGENCE_17PSI_ZERO_SCREEN_2026-12-31.md) · [Issue history](bugs_report/) · [HermiteStructural](https://github.com/cognitiveforge630/HermiteStructural) · [Mesh generator](https://github.com/cognitiveforge630/FEMPyVistaUnstructuredGrid)

[![GoatCounter analytics](https://img.shields.io/badge/GoatCounter-README%20pixel%20experiment-276749?logo=github&logoColor=white)](https://cognitiveforge.goatcounter.com/)

![GoatCounter README image tracking pixel (experimental, not a reliable GitHub view counter)](https://cognitiveforge.goatcounter.com/count?p=%2Fgithub%2FHermiteHex64_Glenn%2FREADME&t=HermiteHex64_Glenn%20GitHub%20README)

<sub>**README tracking experiment:** This 1×1 GoatCounter image requests a separate `/github/HermiteHex64_Glenn/README` path in the existing Cognitive Forge GoatCounter dashboard. GitHub's image proxy (Camo) can fetch, cache, and serve the image without contacting GoatCounter for each visitor, so these requests **must not** be interpreted as actual unique visitors or complete GitHub README views. Use [GitHub Traffic](https://github.com/cognitiveforge630/HermiteHex64_Glenn/graphs/traffic) for native repository view and visitor counts. [GoatCounter pixel documentation](https://www.goatcounter.com/help/pixel).</sub>
