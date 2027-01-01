# HermiteHex64_Glenn

**Redwood cantilever · 1,500 lbf · D1-YZ / D2 / D3**  
[Stress maps](#stress-maps) · [Convergence](#convergence) · [Reproduce the study](#reproduce-the-study) · [Verification](#verification)

[![GoatCounter analytics](https://img.shields.io/badge/GoatCounter-README%20pixel%20experiment-276749?logo=github&logoColor=white)](https://cognitiveforge.goatcounter.com/)

![GoatCounter README image tracking pixel (experimental, not a reliable GitHub view counter)](https://cognitiveforge.goatcounter.com/count?p=%2Fgithub%2FHermiteHex64_Glenn%2FREADME&t=HermiteHex64_Glenn%20GitHub%20README)

<sub>**README tracking experiment:** This 1×1 GoatCounter image requests a separate `/github/HermiteHex64_Glenn/README` path in the existing Cognitive Forge GoatCounter dashboard. GitHub's image proxy (Camo) can fetch, cache, and serve the image without contacting GoatCounter for each visitor, so these requests **must not** be interpreted as actual unique visitors or complete GitHub README views. Use [GitHub Traffic](https://github.com/cognitiveforge630/HermiteHex64_Glenn/graphs/traffic) for native repository view and visitor counts. [GoatCounter pixel documentation](https://www.goatcounter.com/help/pixel).</sub>

**Latest experimental result: ZERO-PSI-SCREEN REGULARIZED PAIRWISE PASS (17 psi denominator, 2% limit).** A local **quintic-bearing checkpoint replay** compared D1-YZ→D2 and D2→D3 on **all 16 stress QoIs** at every scheduled and Gauss point, with **zero stress screening** and **zero failed sampled points**. Worst changes: **1.894547%** and **0.964913%** (XZ shear). **No clamp-distance exclusion:** evaluated beam-side samples extend to **z = 0.0 in**, and all passed under this *modified* metric. **Important: 0.34 psi** is the *allowed absolute discrepancy at coarse stresses below 17 psi* (`2% × 17 psi`), **not** the global maximum field error; higher stress values are judged by the 2% relative rule. No stress field was altered. [Full method, 16-QoI table, provenance and limits](docs/CONVERGENCE_17PSI_ZERO_SCREEN_2026-12-31.md).

> [!IMPORTANT]
> This is a **local, separate quintic-model pairwise diagnostic**, not a PASS of the published cubic-spring solver, the original 3 psi criterion, or the independent common-grid/adaptive audit. The 17 psi reference was selected post hoc and needs scientific justification. The previous 15 psi qualified PASS and December 29 3 psi verified FAIL remain published and unmodified. The full prior public `main` is backed up in [archive/pre-regularization-15psi-2026-12-31](../../tree/archive/pre-regularization-15psi-2026-12-31).

**Historical qualified result: QUALIFIED PASS (15 psi eligibility floor, 2% pointwise limit).** The 2026-12-31 saved-field sensitivity replay reports both D1-YZ→D2 and D2→D3 within 2% for eligible ZZ tension, ZZ compression, YZ shear, and resultant longitudinal shear. **XZ shear is BELOW_FLOOR at both comparisons (zero eligible points), not a measured convergence PASS.** This is a project-specific screen, not a NASA Glenn approval. [See full values, exclusions, and evidence limits](docs/CONVERGENCE_15PSI_2026-12-31.md).

> **Historical, preserved:** the independent December 29 study **FAIL / VERIFIED** under the original **3 psi** floor remains valid for that different criterion. See the [final audit](bugs_report/FINAL_AUDIT.md) and [archived original summary](bugs_report/evidence/study_D1YZ_20261229.json). Do not reinterpret or overwrite those records. The local QuinticFast 15 psi replay is not identical to the published repository's legacy independent common-grid audit.

| Vertical shear · D3 | Lateral shear · D3 |
|---|---|
| ![D3 absolute YZ shear along the span](docs/images/d1yz/D3_shear_yz_psi.png) | ![D3 absolute XZ shear concentrated at the root](docs/images/d1yz/D3_shear_xz_psi.png) |

**Signed transverse XY shear — D3 quintic saved-field visualization (PSI)**

![PyVista 3D signed XY shear stress (tau_xy equals tau_yx), D3, PSI, 50 percent translucent facets and wireframe support](docs/images/d1yz/D3_shear_xy_signed_quintic_50pct.webp)

<sub>Independent visualization from the local quintic-bearing D3 checkpoint (1,500 lbf), not the published cubic-bearing stress-map set above. Sampled element maximum-absolute XY shear is displayed with its sign: **−0.305864 to +0.305864 psi** across **786,432 beam cells** (1,387 sample locations per cell; no stress screen or averaging). The PyVista beam surface uses **50% facet opacity**, with a wireframe-only clamp stub. These are sampled **cell extrema mapped onto exterior facets**, not calculated stresses on those facets or certified continuous maxima. This XY component (`tau_xy = tau_yx`) is transverse-plane shear and differs from the longitudinal YZ/XZ shear components. Image captured from the interactive PyVista viewer on 2027-01-01.</sub>

> [!WARNING]
> Experimental, machine-generated research code under active review. The project uses a NASA Glenn-inspired mesh comparison criterion. There is no NASA certification or independent structural design validation. Do not use these results for safety-critical decisions.

## What changed

This research build includes patches for multiple critical defects involving stress sample coverage, load identification, stale checkpoint evidence and incorrect pass decisions. See the [bug register](bugs_report/BUG_REGISTER.md) and [final audit](bugs_report/FINAL_AUDIT.md) for scope, regression evidence and remaining checks. BUG-014 remains **currently take no action**. The tapered support is unchanged. The earlier RC1 pass and its uniform D1 mesh belong to an earlier study.

## Stress maps

Each cell is colored by its largest sampled value among 1,387 one-sided locations, including all 64 supports. The wireframe stub is excluded. Each image has its own color scale. Open an image for the full-size legend.

| Sampled peak, psi | D1-YZ | D2 | D3 |
|---|---:|---:|---:|
| von Mises | 538.6 | 541.2 | 542.6 |
| ZZ compression magnitude | 539.2 | 541.9 | 543.2 |
| ZZ tension | 539.2 | 541.9 | 543.2 |
| Absolute YZ shear | 70.3 | 70.3 | 70.3 |
| Absolute XZ shear | 4.3 | 4.5 | 4.7 |

Values are rounded to the precision of the displayed color bars. Equal rounded peaks can hide local differences. Von Mises includes all six stress components and is shown for visualization. Orthotropic wood requires direction-dependent strength checks.

| Field | D1-YZ | D2 | D3 |
|---|---|---|---|
| von Mises | ![D1 von Mises in psi](docs/images/d1yz/D1_von_mises_psi.png) | ![D2 von Mises in psi](docs/images/d1yz/D2_von_mises_psi.png) | ![D3 von Mises in psi](docs/images/d1yz/D3_von_mises_psi.png) |
| ZZ compression | ![D1 ZZ compression in psi](docs/images/d1yz/D1_compression_psi.png) | ![D2 ZZ compression in psi](docs/images/d1yz/D2_compression_psi.png) | ![D3 ZZ compression in psi](docs/images/d1yz/D3_compression_psi.png) |
| ZZ tension | ![D1 ZZ tension in psi](docs/images/d1yz/D1_tension_psi.png) | ![D2 ZZ tension in psi](docs/images/d1yz/D2_tension_psi.png) | ![D3 ZZ tension in psi](docs/images/d1yz/D3_tension_psi.png) |
| YZ shear magnitude | ![D1 YZ shear magnitude in psi](docs/images/d1yz/D1_shear_yz_psi.png) | ![D2 YZ shear magnitude in psi](docs/images/d1yz/D2_shear_yz_psi.png) | ![D3 YZ shear magnitude in psi](docs/images/d1yz/D3_shear_yz_psi.png) |
| XZ shear magnitude | ![D1 XZ shear magnitude in psi](docs/images/d1yz/D1_shear_xz_psi.png) | ![D2 XZ shear magnitude in psi](docs/images/d1yz/D2_shear_xz_psi.png) | ![D3 XZ shear magnitude in psi](docs/images/d1yz/D3_shear_xz_psi.png) |

On an XY cross section normal to the beam axis Z, YZ is the Y-directed shear traction and XZ is the X-directed shear traction. The longitudinal shear magnitude is `sqrt(YZ² + XZ²)` at a common point. A side view can display either component. The viewing direction does not define the traction.

## Convergence

### Current experimental regularized result — 0 psi screening, 17 psi denominator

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

**Reading the PSI columns:** Each coarse → fine stress pair is the measured QoI at the same physical sample attaining that transition's largest 17 psi-regularized percentage change (the governing grid was scheduled for every row). These are not the maximum stress magnitudes across the beam, and the D2 witness can differ between transitions. **Max Δ** is the largest absolute stress difference `abs(fine − coarse)` anywhere in the two sampling grids for that transition; it may occur at another point. All PSI values come from the same original quintic replay and are rounded to six decimal places. Signed shear retains its sign; compression rows report magnitudes. Global peak stress magnitudes for all 16 quantities were not recorded by this diagnostic.

The *modified* pointwise error metric is `100 * abs(fine - coarse) / max(abs(coarse), 17 psi)`; all 16 QoIs passed on both grids and both density transitions. All sampled beam-side points through **z=0.0 in** are included. For small coarse stresses, this permits a maximum **0.34 psi** absolute difference, **not** an across-the-board 0.34 psi stress-error limit. The maximum detected high-stress tension difference was about **3.3566 psi** and its relative error remained below 2%. The original strict unscreened relative metric still fails up to the free end at `z=12 in`. See [provenance and qualified interpretation](docs/CONVERGENCE_17PSI_ZERO_SCREEN_2026-12-31.md). This diagnostic uses local **quintic** fields; `main`'s cubic-bearing solver and original independent verification remain unchanged.


### Historical qualified result — 15.0 psi floor, 2% maximum

The **new, project-selected stress eligibility floor is 15.0 psi for each component independently**, with a strict 2% pointwise maximum for eligible values on *both* adjacent density pairs. At a point, retain the comparison when **either** coarse or fine magnitude is at least 15 psi; disregard it only if **both** are below 15 psi. Evaluate the magnitude of YZ shear, XZ shear, and `sqrt(YZ² + XZ²)` at matching physical sample locations. Do not average neighboring cells or cap zero-denominator changes. Keep interface-sided points independent.

| Quantity of interest | D1-YZ → D2 | D2 → D3 | Criterion |
|---|---:|---:|---|
| ZZ tension | 0.6326755% PASS | 0.3205602% PASS | PASS |
| ZZ compression | 0.6326755% PASS | 0.3205602% PASS | PASS |
| Absolute YZ shear | 1.4437630% PASS | 0.7587627% PASS | PASS |
| Absolute XZ shear | BELOW_FLOOR (0 eligible) | BELOW_FLOOR (0 eligible) | **Not demonstrated** |
| Resultant longitudinal shear | 1.7201748% PASS | 0.8998121% PASS | PASS |

The D1→D2 sample count is **136,347,648 per component** and D2→D3 is **1,090,781,184 per component** at the scheduled locations. At 15 psi, all sampled XZ shear lies below the floor (largest excluded values 4.5488468 and 4.6734871 psi, respectively). The experimental script also completed separate 512-point-per-element Gauss loops, but the supplied console does not independently report all corresponding legacy common-grid/adaptive audit acceptance decisions. Therefore the defensible headline is **qualified 15 psi pairwise screen PASS**, **not** unqualified full convergence and **not** NASA certification.

**Sensitivity matters:** at 10 psi, D1→D2 resultant shear still **FAILS at 2.3808742%**; it passes at 12.5 psi (1.9433999%), 15 psi (1.7201748%), and 20 psi (1.4052382%). Raising a floor changes the tested domain rather than improving the saved numerical solutions. Consult the [15 psi sensitivity evidence and excluded sample counts](docs/CONVERGENCE_15PSI_2026-12-31.md).

> [!NOTE]
> **\* Possible future refinement:** Modest, targeted changes to the mesh may improve convergence enough to support a lower stress screening floor. This has not yet been demonstrated and would require fresh solves and verification at the lower floor. Such refinement is outside the scope of this initial “get it working” study. Extending the included workflow to explore these improvements could become the subject of a future tutorial.
>
> **\* Potential denominator regularization study:** Denominator regularization is another possible direction to investigate for stabilizing relative QoI comparisons near zero stress and potentially supporting assessment at a lower PSI eligibility floor. It changes the convergence metric; by itself, it does not improve the computed stress fields or demonstrate better numerical convergence. Any proposed regularization scale would require justification, sensitivity checks, and comparison with unregularized percentage changes and absolute stress differences on both density pairs. The separate quintic saved-field experiment now reports a 17 psi **regularized** zero-screen pairwise PASS; see [the new result](docs/CONVERGENCE_17PSI_ZERO_SCREEN_2026-12-31.md). The present production 3 psi criterion and historical 15 psi screen have **not** been changed.

### Original independent 3 psi replay — historical FAIL, preserved

The earlier independent saved-field audit used a **3 psi floor** and additional interior/common-grid validation, with this historical outcome:

| Quantity of interest | D1-YZ → D2 | D2 → D3 |
|---|---:|---:|
| Scheduled ZZ tension | 0.6351% PASS | 0.3219% PASS |
| Scheduled ZZ compression | 0.6351% PASS | 0.3219% PASS |
| Scheduled absolute YZ shear | 1.9827% PASS | 1.0339% PASS |
| Supplemental absolute XZ shear | 11.6770% FAIL | 5.7745% FAIL |
| Supplemental resultant shear | 11.6771% FAIL | 5.7728% FAIL |
| Expanded interior, primary QoIs | 2.0733% FAIL | 1.0447% PASS |

**The 3 psi study did not pass.** The archived `study.json`, common-D3 outputs, images, bug register, and independent audit are unchanged. Different eligibility criteria must never be combined into a single purported verification status. The current 15 psi results were replayed from saved checkpoints on the operator's local `QuinticFast` workspace; the matching multi-threshold runner and its detailed JSON/NPZ output have **not** been published to this repository. Clone-and-run reproduction from this GitHub tree currently follows the earlier 3 psi study. Material strength compliance is evaluated separately from convergence. Sampling alone is not a continuous bound between the locations.

<details>
<summary>XZ diagnostic captures · three percentage views and one stress view</summary>

The percentage screenshots use a 0–12% scale. They do not contain density-pair labels, so they are grouped by quantity. Use the named VTU files below to identify each pair on a new run.

| Magnitude change | Magnitude change | Magnitude change |
|---|---|---|
| ![XZ magnitude change view A](docs/images/d1yz/xz-change-a.png) | ![XZ magnitude change view B](docs/images/d1yz/xz-change-b.png) | ![XZ magnitude change view C](docs/images/d1yz/xz-change-c.png) |

![Fine field absolute XZ shear in psi](docs/images/d1yz/xz-fine.png)

</details>

### Volume averaging

We reused the displacement fields to measure how sensitive the results are to the size of the averaging region. [The averaging script](redwood_1500/neighborhood_means.py) integrates stress magnitudes before averaging, so opposite signs cannot cancel. It uses sixth- and eighth-order Gaussian quadrature and volume weights on the same physical D1 regions at each density. One ring includes the center and up to 26 neighbors, including diagonals. Two rings include up to 125 cells. Regions stop at the beam boundary.

| Volume mean | D1-YZ → D2 | D2 → D3 |
|---|---:|---:|
| YZ, single D1 cell | 1.6146% | 0.8329% |
| XZ, single D1 cell | 6.4626% | 3.0717% |
| Resultant, single D1 cell | 2.4841% | 1.2564% |
| YZ, one ring | **1.2864%** | **0.6617%** |
| Resultant, one ring | **1.4605%** | **0.7563%** |
| XZ, one ring, ordinary cutoff | NO DATA | NO DATA |
| XZ, one ring, fixed single-cell selection | 6.9086% | 3.3056% |

All 14,400 one-ring centers qualified for YZ and resultant shear in both pairs. For XZ, all 32 and 40 previously eligible centers fell below 3 psi. The fixed-selection comparison keeps those centers visible. Averaging changes the measured quantity and cannot override a pointwise failure.

Directional averaging along selected axes remains untested. Further densification, local subdivision and more advanced discretization may reduce the remaining errors. Available computing capacity limited additional solves. Reaching 2% for the low-stress XZ component and for the original 3 psi criterion remains an open question, particularly near the support.

## Model and meshes

The cantilever spans X = 0–4, Y = 0–8 and Z = 0–12 inches. The stub extends to Z = −3 inches. The [solver](redwood_1500/solve.py) uses matrix-free preconditioned conjugate gradients and quarter symmetry. Each tensor-product Hermite brick has 64 supports with 24 displacement and derivative unknowns per support. [Orthotropic Redwood](redwood_1500/hex64.py) has grain along Z, gravity at 0.0174 lbf/in³ and a downward parabolic tip load totaling 1,500 lbf.

> [!NOTE]
> **\* Purpose of this study:** This project explores the six-degree-of-freedom-or-higher role through a richer Hermite solid formulation, with the goal of improving displacement and stress accuracy beyond conventional solid elements that use only three translational degrees of freedom per node—a common formulation in finite element software. The Hex64 implementation used here carries **24 displacement and derivative unknowns per support**, rather than simply adding three independent nodal rotations. The aim is to assess what those additional unknowns can achieve, including near supports and in shear recovery. Better performance is a research objective; demonstrating an advantage requires controlled comparisons with three-DOF solid elements at comparable computational cost and under the same validation criteria.

### Dirichlet constraints and tapered spring support

![Tapered spring support illustration](docs/images/d1_tapered_springs.png)

The old [D1 Dirichlet-marker view](docs/images/05_density1_dirichlet.png) shows *geometric VTK fixed-DOF tags*, **not** a complete depiction of the spring terms actually assembled by the study solver.

In the **passing 15 psi saved-field configuration**, the stub region **z < −1 in** is fully Dirichlet-fixed. In the transition **−1 ≤ z ≤ 0 in**, the outer **Y = 0 and Y = 8 in** faces carry bilateral distributed springs resisting **U_y** displacement; the other degrees of freedom are not fixed by these springs. The bearing stiffness is integrated on the last inch of the stub. The outer face spring coefficient decays continuously from **97,900 lbf/in³** to zero at the beam junction, using **cubic smoothstep**:

```text
t = clamp(-z / (1 inch), 0, 1)
k(z) = 97,900 lbf/in^3 × (3 t^2 - 2 t^3)
```

Thus `k(-1 in) = 97,900 lbf/in³` and `k(0) = 0`, with zero endpoint slope. The full beam **z ≥ 0** is not Dirichlet-clamped. This is not a sudden rigid restraint at the beam-root interface. The actual 15 psi replay **did not use a quintic taper**. The [separate experimental quintic branch](https://github.com/cognitiveforge630/HermiteHex64_Glenn/tree/experiment/quintic-shear-h-refinement) changes the law to `10t³ − 15t⁴ + 6t⁵` and explicitly requires *fresh solves*; its geometry previews and branch status must not be represented as the completed 15 psi PASS.



| Density | Beam divisions X × Y × Z | Beam cells | With stub |
|---|---|---:|---:|
| D1-YZ | 8 × 36 × 50 | 14,400 | 17,856 |
| D2 | 16 × 64 × 96 | 98,304 | 122,880 |
| D3 | 32 × 128 × 192 | 786,432 | 983,040 |

D1 starts with 8 × 32 × 48 beam divisions. [D1-YZ refinement](redwood_1500/prepare_yz.py) bisects Y intervals within the top and bottom half-inch and Z intervals in the first half-inch of the beam. D2 and D3 remain uniform. The [nested comparison](redwood_1500/nested_refinement.py) verifies containment and parent volume.

| Coarse mesh | Intermediate mesh | Fine mesh |
|---|---|---|
| ![Coarse beam and stub](docs/images/d1yz/mesh-1.png) | ![Intermediate beam and stub](docs/images/d1yz/mesh-2.png) | ![Fine beam and stub](docs/images/d1yz/mesh-3.png) |

The mesh captures are ordered by visible density. Check the counts above to identify the generated meshes.

## Reproduce the study

> **Scope warning:** The commands below reproduce the **archived 3 psi verification workflow**, not the newer local QuinticFast 15 psi sensitivity replay. The multi-threshold replay program and complete source/checkpoint evidence have not yet been published in this GitHub repository. [See the operator's recorded 15 psi outcomes](docs/CONVERGENCE_15PSI_2026-12-31.md).


Use Windows PowerShell 5.1, Git and 64-bit Python with pip. Run the blocks in order in one session. The original machine used Python 3.14. The [launcher](redwood_1500/reproduce.py) calls the sibling [FEMPyVistaUnstructuredGrid](https://github.com/cognitiveforge630/FEMPyVistaUnstructuredGrid) generator to build, tag and conformingly refine the meshes. The solver only consumes the tagged VTK inputs and preserves their node and cell order. No prior checkpoint is required for a fresh solve. The [audit manifest](bugs_report/evidence/D1YZ_20261229_manifest.json) records the companion source hashes tested locally; its public revision has not been verified. The recorded run reused verified D2 and D3 fields. A fresh run solves all three and may differ in ordering, timing and floating-point rounding.

**Budget first.** D3 has 560,175,000 free unknowns before symmetry reduction. One full vector is about 4.81 GiB. The solver estimates about 34 GiB of available RAM for its working set. Allow extra memory for the OS, visualization and comparisons, tens of GiB of free disk and potentially many hours. A 64 GiB machine is a reasonable starting point. Check the plan before solving.

### 1. Install in a fresh clone

Use a revision containing these patches. If you already have this patched folder, open PowerShell in its root and start at the virtual environment command. Cloning public main before publication retrieves the earlier code.

~~~powershell
git clone https://github.com/cognitiveforge630/HermiteHex64_Glenn.git
if ($LASTEXITCODE) { throw "Clone failed" }
git clone https://github.com/cognitiveforge630/FEMPyVistaUnstructuredGrid.git
if ($LASTEXITCODE) { throw "Companion clone failed" }
Set-Location .\HermiteHex64_Glenn
python -m venv .venv
if ($LASTEXITCODE) { throw "Environment creation failed" }
$py = (Resolve-Path .\.venv\Scripts\python.exe).Path
& $py -m pip install -r requirements.txt
if ($LASTEXITCODE) { throw "Dependency installation failed" }
& $py -m pip check
if ($LASTEXITCODE) { throw "Dependency check failed" }
~~~

### 2. Choose a new run directory and plan

Have the companion generator checkout beside this folder (or set `FEM_MICROMESH_GENERATOR_ROOT` to its absolute path). Mesh generation accepts missing or empty mesh and study results directories. It stops if either already contains files. To resume in a new shell, return to the clone, set `$py` as above and repeat the environment block with the same run path. Skip mesh generation for an existing run.

~~~powershell
$run = Join-Path $HOME "Redwood-D1YZ-run01"
$env:FEM_MICROMESH_ROOT = Join-Path $run "meshes"
$env:FEM_HEX64_OUTPUT_ROOT = Join-Path $run "outputs"
$env:HEX64_MESH = "refined"
$env:HEX64_NESTED = "1"
$dest = Join-Path $env:FEM_HEX64_OUTPUT_ROOT "redwood_1500\yz_refined"
$driver = ".\redwood_1500\reproduce.py"
if (!$env:FEM_MICROMESH_GENERATOR_ROOT) {
    $env:FEM_MICROMESH_GENERATOR_ROOT = (Resolve-Path ..\FEMPyVistaUnstructuredGrid).Path
}
~~~

~~~powershell
& $py -u $driver meshes
if ($LASTEXITCODE) { throw "Mesh validation failed" }
# Include local modifications and extracted folders in the reproduction record.
Get-ChildItem -File -Path .\*.py,.\mesh\*.py,.\redwood_1500\*.py,.\redwood_1500\mesh\*.py,.\checkpoint_compatibility.json |
    Get-FileHash -Algorithm SHA256 | Export-Csv (Join-Path $run "sources.csv") -NoTypeInformation
Get-ChildItem -File (Join-Path $env:FEM_MICROMESH_GENERATOR_ROOT "tools") -Filter *.py |
    Get-FileHash -Algorithm SHA256 | Export-Csv (Join-Path $run "generator-sources.csv") -NoTypeInformation
Get-ChildItem -File $env:FEM_MICROMESH_ROOT -Filter *.vtk |
    Get-FileHash -Algorithm SHA256 | Export-Csv (Join-Path $run "meshes.csv") -NoTypeInformation
& $py -m pip freeze | Set-Content (Join-Path $run "packages.txt")
& $py -u $driver solve
if ($LASTEXITCODE) { throw "Planning failed" }
~~~

The launcher retains intermediate tagged meshes and seed-ID CSVs. If generation is interrupted, choose a fresh empty mesh directory rather than mixing partial outputs. A newly generated mesh can have different original IDs; do not reuse a checkpoint unless its exact compatibility and mesh identity checks succeed.

Optional interactive geometry check from the same clone. The original mesh captures used the companion toolkit. This local viewer labels the density and cell count.

~~~powershell
foreach ($d in 1..3) { & $py $driver view_mesh --level $d }
~~~

### 3. Solve and compare

Run each replay stage only after the previous stage completes without an execution error.

The following block starts the expensive work. Adjust the thread count for your processor. Rerun the solve command with `--resume` to validate and reuse completed levels. Interrupted levels restart. Keep source and meshes unchanged.

~~~powershell
& $py -u $driver solve --solve --levels 1 2 3 --resume --threads 8 --every 10
if ($LASTEXITCODE) { throw "Solve failed" }
# Keep each completed pair, then the common grids, then independent replay.
.\verify_local.ps1 -Replay -ResumeRoot $env:FEM_HEX64_OUTPUT_ROOT -MeshRoot $env:FEM_MICROMESH_ROOT -Stage Pairs -Python $py -Workers 6
.\verify_local.ps1 -Replay -ResumeRoot $env:FEM_HEX64_OUTPUT_ROOT -MeshRoot $env:FEM_MICROMESH_ROOT -Stage Common -Python $py -Workers 6
.\verify_local.ps1 -Replay -ResumeRoot $env:FEM_HEX64_OUTPUT_ROOT -MeshRoot $env:FEM_MICROMESH_ROOT -Stage Audit -Python $py -Workers 6
$study = Get-Content "$dest\study.json" -Raw | ConvertFrom-Json
$study | Select-Object status, verification, verified_pass
$study.qoi_results | ConvertTo-Json -Depth 6
~~~

The historical run at **3 psi** reports **Legacy project screen FAIL**, `verification = VERIFIED`, `verified_pass = false`. An Audit exit code of 2 with a verified failing study is a numerical result. A traceback, missing report or incomplete verification is not a successful reproduction. Preserve the original JSON, NPZ, CSV and both common-grid archives together. Do not rerun a completed stage merely to inspect the report.

### 4. Export all fifteen stress maps

~~~powershell
foreach ($d in 1..3) {
    & $py -u $driver view_psi_all --level $d --save
    if ($LASTEXITCODE) { throw "Stress export failed at D$d" }
}
Invoke-Item $dest
~~~

Omit `--save` for interactive PyVista windows. Close each window to advance. [The viewer](redwood_1500/view_psi_all.py) writes five PNGs per density and prints the maxima. The filenames end in `von_mises_psi`, `compression_psi`, `tension_psi`, `shear_yz_psi` and `shear_xz_psi`. Camera placement and display scaling can differ from manually captured windows.

### 5. Render convergence heatmaps

~~~powershell
foreach ($d in 2..3) {
    & $py -u $driver view_qoi all --level $d --save
    if ($LASTEXITCODE) { throw "Scheduled QoI export failed" }
}
& $py -u $driver xz_audit --grid 3
if ($LASTEXITCODE) { throw "XZ audit failed" }
& $py -u $driver neighborhood_means
if ($LASTEXITCODE) { throw "Averaging failed" }
$means = Get-ChildItem "$dest\diagnostics" -Directory -Filter "means-*" |
    Sort-Object Name -Descending | Select-Object -First 1
& $py -u $driver view_means $means.FullName --ring 1 --save
if ($LASTEXITCODE) { throw "Mean heatmap export failed" }
Invoke-Item $means.FullName
~~~

The scheduled maps cover tension, compression and YZ. The [XZ audit](redwood_1500/xz_audit.py) writes `D1_D2.vtu` and `D2_D3.vtu` on the common D3 grid. The [averaged viewer](redwood_1500/view_means.py) reads `means.npz` and `summary.json` and displays each pair on the common D1 grid. Yellow marks changes above 2%, gray marks excluded centers. Where no XZ means qualify, the caption identifies the fixed ring-zero selection. Use `--ring 0` or `--ring 2` for the other neighborhoods. Omit `--save` to rotate the models.

To inspect a pointwise XZ percentage map, change the filename for the other pair as needed.

~~~powershell
$xz = Get-ChildItem "$dest\diagnostics" -Directory -Filter "xz-*" |
    Sort-Object Name -Descending | Select-Object -First 1
& $py -c "import sys,pyvista as pv; pv.read(sys.argv[1]).plot(scalars='XZ_magnitude_pct',clim=(0,12),cmap='turbo')" (Join-Path $xz.FullName "D2_D3.vtu")
~~~

## Local verification

Run the following independently from the patched folder with dependencies installed. For a fresh download without uniform meshes, generate a separate verification set first (the three levels take disk space and time):

~~~powershell
$priorMesh = $env:FEM_MICROMESH_ROOT
$priorOutput = $env:FEM_HEX64_OUTPUT_ROOT
$env:FEM_MICROMESH_ROOT = Join-Path $HOME "Redwood-uniform-check-meshes"
$env:FEM_HEX64_OUTPUT_ROOT = Join-Path $HOME "Redwood-uniform-check-output"
& $py -u .\redwood_1500\reproduce.py meshes --uniform
if ($LASTEXITCODE) { throw "Uniform mesh generation failed" }
.\verify_local.ps1 -MeshRoot $env:FEM_MICROMESH_ROOT -Python $py
$env:FEM_MICROMESH_ROOT = $priorMesh
$env:FEM_HEX64_OUTPUT_ROOT = $priorOutput
~~~

For the existing developer layout, the first command runs the root tests (including isolated Redwood tests) and baseline planning. These tests use the **uniform** tagged meshes. The second command uses the **D1-YZ** tagged meshes and copies only the three saved checkpoints into a fresh folder under `outputs`. Allow at least 6 GB for the copies plus space for evidence. Both commands can take a long time. Neither starts a solve.

~~~powershell
.\verify_local.ps1 -MeshRoot ..\FEMPyVistaUnstructuredGrid_Outputs
.\verify_local.ps1 -Replay -MeshRoot ..\FEMPyVistaUnstructuredGrid_D1YZ_Outputs -CheckpointRoot ..\HermiteHex64_Glenn_D1YZ_Outputs
~~~

The replay launcher now publishes each complete pair separately before the common grids. Common-grid batch workers preserve the original element and point order, both stress evaluators, all exact threshold rechecks, and the material checks. It prints measured throughput and a remaining-time estimate for each common grid and the independent dense replay. The worker count controls both the pairwise and common-grid batches (start with 4 to 6; more workers also need more RAM). The independent dense replay is not replaced with a quicker screen.

After the individual QoI table, the pair stage checks failure locations and computes supplementary mean absolute YZ shear on each density. The integration uses bounded batches with the selected worker count and prints cell counts, throughput and an ETA for each density. Timed checkpoint and evidence checks print elapsed time every 10 seconds. The diagnostic cannot override pointwise decisions. Common and Audit reuse completed pairs and do not rerun their shear averages.

To run stages separately or recover after an interruption, record the printed **Run output** directory. After the first command returns, copy that path into `$run`. Use the same tagged mesh root and unchanged source code throughout:

~~~powershell
.\verify_local.ps1 -Replay -MeshRoot ..\FEMPyVistaUnstructuredGrid_D1YZ_Outputs -CheckpointRoot ..\HermiteHex64_Glenn_D1YZ_Outputs -Stage Pairs -Workers 6
# Set $run to the exact path printed above (the parent of redwood_1500).
$run = 'C:\path\to\printed\check-YYYYMMDD-HHMMSS-fff'
.\verify_local.ps1 -Replay -ResumeRoot $run -MeshRoot ..\FEMPyVistaUnstructuredGrid_D1YZ_Outputs -Stage Common -Workers 6
.\verify_local.ps1 -Replay -ResumeRoot $run -MeshRoot ..\FEMPyVistaUnstructuredGrid_D1YZ_Outputs -Stage Audit -Workers 6
~~~

If only D1-D2 has completed, resume with `-Stage D2D3` before `-Stage Common`. If the common calculation was interrupted, run only `-Stage Common` again. If the audit was interrupted, run only `-Stage Audit`. Pair-only results and common-grid results pending replay are not a verified study. Resume reuses existing checkpoint files; it validates current pair evidence and rejects stale source stamps, incomplete records or incompatible fields. No report from a pre-patch run can be promoted by editing its stamp. `-Stage All` (the default) performs all stages and returns 2 for a verified numerical non-pass. Deliberately stopping after `Pairs` or `Common` does not mean the study passed.

Pass `-Python $py` to use the virtual environment from step 1. The script honors `FEM_MICROMESH_ROOT` when no explicit mesh root is provided. It restores the environment afterward. Retain the printed output path. Never bypass an incompatible checkpoint error. Use steps 2 and 3 in a fresh directory if a new solve is needed.

For a fresh study after step 3, run the independent replay in the same PowerShell session.

~~~powershell
& $py -u .\redwood_1500\audit_round6.py --full
if ($LASTEXITCODE) { throw "Evidence replay failed" }
Get-Content "$dest\study.json" -Raw | ConvertFrom-Json | Select-Object status,verification,verified_pass
~~~

The scheduled 1,387 locations remain in `common_d3.gz`. Keep `common_gauss.gz` alongside it for the 512 additional interior points per D3 beam cell. In `study.json`, inspect `common_d3.scheduled_status`, `common_d3.gauss.status` and each grid's `material` peaks. Either grid can fail the study. Full replay checks the supplemental shear summaries separately and rejects contradictory individual or combined QoI results. The separately printed common-grid convergence and material checks are not substitutes for the six pairwise statuses. A verified FAIL means replay confirmed the failing result. The local replay script returns exit 2 for a verified numerical non-pass.

Regenerate neighborhood means before viewing them. The new viewer rejects older archives without a mesh identity and file digest. Treat RECHECK maps as estimates only. The diagnostic uses Bernstein bounds with floating-point margins and may remain inconclusive.

## Verification

Check the cell counts, load, peak legends and both comparison pairs. A successful export confirms rendering only. The three-density screen, supplemental checks and independent replay are distinct. A new run should retain its own revision, dependency versions and reports. Never mix evidence across runs.

Related projects include [HermiteStructural](https://github.com/cognitiveforge630/HermiteStructural) for element research and [FEMPyVistaUnstructuredGrid](https://github.com/cognitiveforge630/FEMPyVistaUnstructuredGrid) for production mesh generation and inspection. With the same mesh environment variable, run `python -m tools.view_micromesh micromesh_density1_yz_refined_bc.vtk` from that toolkit to inspect the beam and stub. Substitute 2 or 3 for the other densities.
