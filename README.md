# HermiteHex64_Glenn

**Redwood cantilever · 1,500 lbf · Quintic spring taper**

**All 16 stress quantities passed the regularized 2% test on both mesh transitions.** The recorded replay checked every scheduled and Gauss sample on the beam, including the beam side of the clamp at z = 0. No low-stress samples were excluded.

| Mesh transition | Largest regularized change | Governing component | Failed samples |
|---|---:|---|---:|
| D1-YZ → D2 | 1.894547% | XZ shear | 0 |
| D2 → D3 | 0.964913% | XZ shear | 0 |

[Reproduce the study](#reproduce-the-study) · [Stress maps](#stress-maps) · [Mesh graphics](#mesh-density-and-screenshots) · [Quintic springs](#quintic-springs) · [All 16 results](#convergence) · [Signed XY shear](#signed-xy-shear)

For each stress quantity in psi, the test is `100 × |fine − coarse| / max(|coarse|, 17) ≤ 2`. It compares values at the same physical point on the same element side. Below 17 psi in magnitude, the allowed difference is **0.34 psi**. Above 17 psi it is **2% of the coarse magnitude**. Regularization changes only this comparison. It leaves the computed stresses unchanged.

> [!IMPORTANT]
> The 17 psi reference was chosen after examining the data. The PASS applies to sampled pairwise convergence under that rule. It establishes neither a bound between samples nor structural safety. This is experimental research without NASA certification. The [recorded evidence](docs/evidence/regularization_17psi_zero_floor_compact.json) comes from a local replay. A complete fresh solve from this branch still needs independent confirmation.

## Model, mesh graphics, and Dirichlet supports

The model is a **4 × 8 × 12 inch Redwood cantilever** with a **3 inch stub**, carrying a 1,500 lbf tip force plus gravity. It uses the 64-support, tensor-product Hermite discretization with 24 displacement/derivative unknowns per support. The study investigates richer-than-standard-three-translation-DOF solid formulations, without claiming a controlled superiority result.

### Mesh density and screenshots

| Density | Beam divisions X × Y × Z | Beam cells | Total with stub |
|---|---|---:|---:|
| D1-YZ | 8 × 36 × 50 | 14,400 | 17,856 |
| D2 | 16 × 64 × 96 | 98,304 | 122,880 |
| D3 | 32 × 128 × 192 | 786,432 | 983,040 |

D1 begins with an 8 × 32 × 48 beam grid, then refines Y near the outer edges and Z near the clamp. D2 and D3 retain their uniform grids.

| **Coarse mesh** | **Intermediate mesh** | **Fine mesh** |
| --------------- | --------------------- | ------------- |
| ![Coarse cantilever and stub](docs/images/d1yz/mesh-1.png) | ![Intermediate cantilever and stub](docs/images/d1yz/mesh-2.png) | ![Fine cantilever and stub](docs/images/d1yz/mesh-3.png) |

### Dirichlet boundary conditions and quintic spring taper

![Original fixed-stub and tapered-spring support graphic](docs/images/d1_tapered_springs.png)

**Graphic provenance:** This is the pre-existing spring/support illustration, retained as a **schematic of geometry and support placement**. It must **not** be interpreted as an exact drawing of the new spring polynomial. The **current executable law is quintic**, `10t³ − 15t⁴ + 6t⁵`, integrated by ten-point Gauss quadrature; see [Quintic springs](#quintic-springs). It is **not** the former cubic `3t² − 2t³` law.

At **z < −1 in**, the stub is fully fixed. Over **−1 ≤ z ≤ 0 in**, the outer faces **Y = 0 and Y = 8 in** have distributed Y-displacement springs, fading to **zero stiffness at z = 0**. The beam is not directly fixed across its root face. The VTK Dirichlet marker images show tagged mesh constraints, **not** the separately integrated spring stiffness:

| D1 constraint tags | D2 constraint tags | D3 constraint tags |
|---|---|---|
| ![D1 Dirichlet](docs/images/05_density1_dirichlet.png) | ![D2 Dirichlet](docs/images/06_density2_dirichlet.png) | ![D3 Dirichlet](docs/images/07_density3_dirichlet.png) |


## Stress maps

**Provenance warning:** All fifteen D1-YZ/D2/D3 images below are retained from the previous public `main`. They show **historical, cubic-bearing sampled fields** and their displayed peak values, **not newly generated quintic results**. The current regularized numerical results below come from separately replayed **quintic-bearing** checkpoints. To regenerate equivalent stress-map types from the quintic checkpoints use [Step 7](#step-7---export-the-pyvista-stress-maps-in-psi). Their peak values may differ. The separate [signed XY map](#signed-xy-shear) was captured from quintic data.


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

<details>
<summary>Additional screenshots carried over from the former main README — historical studies</summary>

These images use earlier boundary conditions or comparison rules and do **not** establish the present quintic regularized PASS.

| Earlier stress gallery | D1 | D2 | D3 |
|---|---|---|---|
| Von Mises | ![Earlier D1 Von Mises](docs/images/D1_von_mises_psi.png) | ![Earlier D2 Von Mises](docs/images/D2_von_mises_psi.png) | ![Earlier D3 Von Mises](docs/images/D3_von_mises_psi.png) |
| ZZ compression | ![Earlier D1 ZZ compression](docs/images/D1_compression_psi.png) | ![Earlier D2 ZZ compression](docs/images/D2_compression_psi.png) | ![Earlier D3 ZZ compression](docs/images/D3_compression_psi.png) |
| ZZ tension | ![Earlier D1 ZZ tension](docs/images/D1_tension_psi.png) | ![Earlier D2 ZZ tension](docs/images/D2_tension_psi.png) | ![Earlier D3 ZZ tension](docs/images/D3_tension_psi.png) |
| Shear | ![Earlier D1 Shear](docs/images/D1_shear_psi.png) | ![Earlier D2 Shear](docs/images/D2_shear_psi.png) | ![Earlier D3 Shear](docs/images/D3_shear_psi.png) |

| Prior density comparison | Tension | Compression | Shear |
|---|---|---|---|
| D1 to D2 | ![D1_D2 tension](docs/images/D1_D2_tension.png) | ![D1_D2 compression](docs/images/D1_D2_compression.png) | ![D1_D2 shear](docs/images/D1_D2_shear.png) |
| D2 to D3 | ![D2_D3 tension](docs/images/D2_D3_tension.png) | ![D2_D3 compression](docs/images/D2_D3_compression.png) | ![D2_D3 shear](docs/images/D2_D3_shear.png) |

The three archived XZ percentage screenshots have no density-pair labels; their order here is not an inferred assignment.

| XZ percentage A | XZ percentage B | XZ percentage C |
|---|---|---|
| ![XZ change A](docs/images/d1yz/xz-change-a.png) | ![XZ change B](docs/images/d1yz/xz-change-b.png) | ![XZ change C](docs/images/d1yz/xz-change-c.png) |

![Earlier fine XZ stress in PSI](docs/images/d1yz/xz-fine.png)

</details>


## Reproduce the study

These instructions target **the published quintic solver with 0 PSI screening and a 17 PSI regularized denominator**, not the old cubic or 3 PSI strict-relative workflow. Follow the steps in a single **Windows PowerShell 5.1** session. A **fresh full D3 reproduction from the published branch is still awaiting independent confirmation**; the PASS values are grounded in the recorded local quintic replay.

### Step 1 — Check hardware and prerequisites

Install Git and 64-bit Python with `venv` and `pip`; the interpreter must support the pinned NumPy/SciPy/Numba/PyVista dependencies as resolved by pip. Have at least **64 GiB RAM** as a practical starting point; D3's working-set estimate is approximately **34 GiB of available memory** plus Windows and visualization overhead. Reserve **tens of GiB of disk space** and allow substantial runtime. The process uses CPU and may require many hours. Nothing from the old `C:\workspace\QuinticFast` directory is needed.

### Step 2 — Obtain the complete GitHub main branch

~~~powershell
git clone https://github.com/cognitiveforge630/HermiteHex64_Glenn.git
if ($LASTEXITCODE) { throw "Clone failed" }
Set-Location .\HermiteHex64_Glenn
git branch --show-current
git rev-parse HEAD
~~~

Expect `main`. Save the printed commit hash. The runner will fetch the **mesh generator** at the fixed companion revision `2a890218894ff4e08fa4f070bd803156dc95614a`. It keeps generated work under one repository's `outputs\regularized` folder; it does not require a sibling working tree.

### Step 3 — Install dependencies and run short checks

~~~powershell
python -m venv .venv
if ($LASTEXITCODE) { throw "venv failed" }
$py = (Resolve-Path .\.venv\Scripts\python.exe).Path
& $py -m pip install -r requirements.txt
if ($LASTEXITCODE) { throw "Dependency installation failed" }
& $py -m pip check
if ($LASTEXITCODE) { throw "Incompatible dependencies" }
& $py -m pytest -q test_regularized.py
if ($LASTEXITCODE) { throw "Unit checks failed" }
& $py -u .\redwood_1500\export_xy_shear.py --self-test
if ($LASTEXITCODE) { throw "XY synthetic checks failed" }
~~~

These tests exercise small synthetic cases; they do **not** substitute for the production D1/D2/D3 solves.

### Step 4 — Generate and inspect the three meshes (no solve)

~~~powershell
& $py -u .\run_regularized.py plan --threads 8 --workers 6
if ($LASTEXITCODE) { throw "Mesh setup or plan failed" }
& $py -m pip freeze | Set-Content .\outputs\regularized\dependencies.txt
~~~

The runner downloads the pinned companion generator into `outputs\regularized\FEMPyVistaUnstructuredGrid`, generates tagged VTK meshes in `outputs\regularized\meshes`, verifies Cartesian topology, region tags, supports, nested cell mapping and density counts, and prints model memory requirements. The result files will be placed under `outputs\regularized\outputs\redwood_1500\yz_refined`. The runner configures all necessary environment variables.

### Step 5 — Run or resume the quintic D1-YZ, D2 and D3 solves

After completing `plan` above:

~~~powershell
& $py -u .\run_regularized.py resume --threads 8 --workers 6
if ($LASTEXITCODE) { throw "Solve, checkpoint or convergence validation failed" }
~~~

It validates existing compatible checkpoints before reuse, solves missing levels with the **quintic** Y-bearing stiffness and a **PCG target of 1e-10**, and evaluates **16 stress quantities on both D1→D2 and D2→D3**, independently on the **1,387 scheduled** and **512 Gauss** samples per fine beam element. All beam-side points down to **z = 0 in** participate; there is **no eligibility mask**. Each sampled stress quantity q passes when:

`100 × |q_fine − q_coarse| / max(|q_coarse|, 17 PSI) ≤ 2%`

This changes **only the convergence assessment**, not the computed stress field. Low coarse stresses receive an **absolute allowance of 0.34 PSI**, not a blanket bound on stress error.

**One-command alternative:** From a fresh clone *before Step 4*, `& $py -u .\run_regularized.py run --threads 8 --workers 6` both generates meshes and runs the study. **Do not** invoke `run` after `plan`: choose the `plan` + `resume` workflow or the fresh `run` workflow, not both.

### Step 6 — Inspect the verification report and provenance

Look for the exact line:

~~~text
Regularized pairwise PASS: all 64 checks within 2%
~~~

The 64 decisions are **2 mesh pairs × 2 sampling grids × 16 quantities**. Open the newly printed diagnostics directory `outputs\regularized\outputs\redwood_1500\yz_refined\diagnostics\regularization-expanded-*` and inspect `summary.json`, `summary.csv` and the packed flag files. In `summary.csv`, filter `floor_psi=0` and `scale_psi=17`. **All 64 rows** must satisfy `eligible=samples`, `failed=0`, and `peak_pct ≤ 2`. The recorded replay's governing XZ shear maxima were **1.894547%** (D1→D2) and **0.964913%** (D2→D3). The runner also reports the maximum difference from the [stored reference](docs/evidence/regularization_17psi_zero_floor_compact.json). A newly passing run can differ numerically from that reference, and such differences should be documented.

To re-check three saved fields **without re-solving** (it still evaluates billions of sample/component comparisons):

~~~powershell
& $py -u .\run_regularized.py replay --workers 6
if ($LASTEXITCODE) { throw "Saved-field replay failed" }
~~~

### Step 7 — Export the PyVista stress maps in PSI

After all checkpoints exist:

~~~powershell
& $py -u .\run_regularized.py maps
if ($LASTEXITCODE) { throw "Stress map export failed" }
& $py -u .\run_regularized.py xy --workers 6
if ($LASTEXITCODE) { throw "XY stress map export failed" }
~~~

`maps` exports **15 new quintic PNG heatmaps** (five stress quantities for D1, D2 and D3) into the current result folder: von Mises, ZZ compression, ZZ tension, absolute YZ shear and absolute XZ shear. The `xy` command opens the signed D3 XY viewer; **close its window** to finish both signed and absolute XY PNG exports. The XY run also records sampled cell extrema, IDs, coordinates and source hashes as JSON/NPZ under `diagnostics`. The screenshots displayed earlier in this README remain **historical** until explicitly replaced by newly verified renders.

### Step 8 — Resume safely and keep a reproducibility record

Use the **same Git revision, root, tagged meshes, spring law and dependencies** throughout. After interruption, repeat `resume`; it verifies saved fields before using them. Do not move old cubic-spring checkpoints into the quintic run or ignore a compatibility error. For a different output directory, pass the **same absolute** `--root C:\some\new\folder` to every stage. If mesh generation fails partway, begin with a **new empty root** rather than splice partial meshes. Retain the commit SHA, `dependencies.txt`, D1/D2/D3 checkpoint files, input hashes, convergence reports, packed flag files and all screenshots.

**Interpretation:** This is an experimental **pairwise sampled** convergence result under a **post-hoc mixed absolute/relative denominator**. It does not establish continuous interpolation error, structural safety, or NASA approval.


## Quintic springs

The cantilever spans X = 0–4, Y = 0–8 and Z = 0–12 inches. The stub extends to Z = −3 inches. The [solver](redwood_1500/solve.py) uses matrix-free preconditioned conjugate gradients and quarter symmetry. Each tensor-product Hermite brick has 64 supports with 24 displacement and derivative unknowns per support. [Orthotropic Redwood](redwood_1500/hex64.py) has grain along Z, gravity at 0.0174 lbf/in³ and a downward parabolic tip load totaling 1,500 lbf.

The stub is fully fixed below z = −1 in. Over the last inch of the stub, bilateral distributed springs act in Y on the y = 0 and y = 8 in faces. The [Redwood solver](redwood_1500/hex64.py) uses **quintic smoothstep** with ten-point Gauss integration along z.

$$
t = -z/(1\\,\\mathrm{in}), \\qquad k(z) = 97{,}900\\,(10t^3-15t^4+6t^5)\\,\\mathrm{lbf/in^3}, \\quad -1\\,\\mathrm{in} \\le z \\le 0
$$

Stiffness drops from 97,900 lbf/in³ at z = −1 in to zero at the beam root. Both slope and curvature vanish at each end. The checkpoint identity includes the taper profile.

### Spring type and directional restraints

The support is a **distributed bilateral (bidirectional) linear elastic Y-displacement spring foundation with a spatially quintic stiffness taper**. Springs on both outer Y faces resist displacement in either +Y or −Y: the restoring traction is `T_y = −k(z) u_y`, with `T_x = T_z = 0` for the spring contribution. This is not unilateral contact, a compression-only spring, or a nonlinear force–displacement law; the quintic variation is with position z, not displacement.

| Region | X displacement | Y displacement | Z displacement |
|---|---|---|---|
| Deep stub (z < −1 in) | Fixed | Fixed | Fixed |
| Transition band (−1 ≤ z < 0 in), Y = 0 and Y = 8 faces | Free | Bilateral tapered spring | Free |
| Transition band, away from the Y faces | Free | Free | Free |
| Beam (z ≥ 0 in) | Free | Free | Free |

Here **free** means no imposed support restraint in that direction, not zero internal stress or zero displacement. The quarter-model additionally enforces symmetry on its cut planes. At z = −1 in the spring stiffness is maximal; at z = 0 it vanishes. The deeper stub fixes all Hermite displacement and derivative unknowns. The VTK Dirichlet markers are mesh tags, not the executable spring law. In [`hex64.py`](redwood_1500/hex64.py), `free_mask()` imposes the deep clamp, `bearing_mass()` integrates the distributed stiffness, and `System.bearing()` / `System.stiffness()` apply it only to the Y-displacement field.


## Signed XY shear

![PyVista 3D signed XY shear stress (tau_xy equals tau_yx), D3, PSI, 50 percent translucent facets and wireframe support](docs/images/d1yz/D3_shear_xy_signed_quintic_50pct.webp)

The D3 PyVista image shows signed transverse shear from **−0.305864 to +0.305864 psi** at **50% facet opacity**. Each of the 786,432 beam cells contributes its largest sampled absolute XY shear with its sign retained. Exterior facets display those cell values. The wireframe marks the stub.

## Convergence

### Current experimental regularized result — 0 psi screening, 17 psi denominator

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
