# HermiteHex64_Glenn

**Redwood cantilever · 1,500 lbf · D1-YZ / D2 / D3**  
[Stress maps](#stress-maps) · [Convergence](#convergence) · [Reproduce the study](#reproduce-the-study) · [Verification](#verification)

How much does a finer mesh change the stress near a tapered support? The two shear components give different answers. Vertical shear dominates the span. Lateral shear is smaller and changes most near the support. **The three-density study still fails the project's 2% pointwise screen.** One-ring volume averages meet 2% for vertical and resultant shear. XZ remains unresolved.

| Vertical shear · D3 | Lateral shear · D3 |
|---|---|
| ![D3 absolute YZ shear along the span](docs/images/d1yz/D3_shear_yz_psi.png) | ![D3 absolute XZ shear concentrated at the root](docs/images/d1yz/D3_shear_xz_psi.png) |

> [!WARNING]
> Experimental, machine-generated research code under active review. The project uses a NASA Glenn-inspired mesh comparison criterion. There is no NASA certification or independent structural design validation. Do not use these results for safety-critical decisions.

## What changed

This research build includes patches for multiple critical defects involving stress sample coverage, load identification, stale checkpoint evidence and incorrect pass decisions. See the [bug register](bugs_report/BUG_REGISTER.md) and [verification notes](bugs_report/VERIFICATION.md) for scope and remaining checks. BUG-014 remains **currently take no action**. The tapered support is unchanged. The earlier RC1 pass and its uniform D1 mesh belong to an earlier study.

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

For each nonnegative quantity of interest (QoI), compare values at matching physical locations before taking the largest change. The project uses `100 × |fine − coarse| / coarse` with a 2% limit for both pairs. Include a location if either value reaches 3 psi. A zero coarse value with an eligible fine value gives an unbounded change. Preserve both sides of element interfaces.

| Maximum change | D1-YZ → D2 | D2 → D3 |
|---|---:|---:|
| Scheduled ZZ tension | 0.6351% | 0.3219% |
| Scheduled ZZ compression | 0.6351% | 0.3219% |
| Scheduled absolute YZ | 1.9827% | 1.0339% |
| Expanded interior check, worst primary QoI | **2.0733%** | 1.0447% |
| Supplemental absolute XZ | **11.6770%** | **5.7745%** |
| Supplemental resultant shear | **11.6771%** | **5.7728%** |

The expanded check catches a failure missed by the scheduled primary samples. XZ and resultant shear are separate diagnostics in this build. The final study status takes precedence over individual lines reporting a pass. Sampling every beam cell gives no bound between sample locations.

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

Directional averaging along selected axes remains untested. Further densification, local subdivision and more advanced discretization may reduce the remaining errors. Available computing capacity limited additional solves. Reaching 2% everywhere remains an open question, particularly near the support.

## Model and meshes

The cantilever spans X = 0–4, Y = 0–8 and Z = 0–12 inches. The stub extends to Z = −3 inches. The [solver](redwood_1500/solve.py) uses matrix-free preconditioned conjugate gradients and quarter symmetry. Each tensor-product Hermite brick has 64 supports with 24 displacement and derivative unknowns per support. [Orthotropic Redwood](redwood_1500/hex64.py) has grain along Z, gravity at 0.0174 lbf/in³ and a downward parabolic tip load totaling 1,500 lbf.

Supports below Z = −1 inch are fixed. Over the final inch, the solver uses bilateral Y springs on both outer Y faces. Stiffness tapers from 97.9 kip/in³ at −1 to zero at 0. The geometric Uy tags in the VTK files are distinct from these solver springs.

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

Use Windows PowerShell 5.1, Git and 64-bit Python with pip. Run the blocks in order in one session. The original machine used Python 3.14. The [launcher](redwood_1500/reproduce.py) builds all three tagged VTK meshes directly from the Cartesian dimensions. No prior checkpoint or companion checkout is required. The recorded run reused verified D2 and D3 fields. A fresh run solves all three and may differ in ordering, timing and floating-point rounding.

**Budget first.** D3 has 560,175,000 free unknowns before symmetry reduction. One full vector is about 4.81 GiB. The solver estimates about 34 GiB of available RAM for its working set. Allow extra memory for the OS, visualization and comparisons, tens of GiB of free disk and potentially many hours. A 64 GiB machine is a reasonable starting point. Check the plan before solving.

### 1. Install in a fresh clone

~~~powershell
git clone https://github.com/cognitiveforge630/HermiteHex64_Glenn.git
if ($LASTEXITCODE) { throw "Clone failed" }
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

Mesh generation accepts missing or empty mesh and study results directories. It stops if either already contains files. To resume in a new shell, return to the clone, set `$py` as above and repeat the environment block with the same run path. Skip mesh generation for an existing run.

~~~powershell
$run = Join-Path $HOME "Redwood-D1YZ-run01"
$env:FEM_MICROMESH_ROOT = Join-Path $run "meshes"
$env:FEM_HEX64_OUTPUT_ROOT = Join-Path $run "outputs"
$env:HEX64_MESH = "refined"
$env:HEX64_NESTED = "1"
$dest = Join-Path $env:FEM_HEX64_OUTPUT_ROOT "redwood_1500\yz_refined"
$driver = ".\redwood_1500\reproduce.py"
~~~

~~~powershell
& $py -u $driver meshes
if ($LASTEXITCODE) { throw "Mesh validation failed" }
git rev-parse HEAD | Set-Content (Join-Path $run "revision.txt")
& $py -m pip freeze | Set-Content (Join-Path $run "packages.txt")
& $py -u $driver solve
if ($LASTEXITCODE) { throw "Planning failed" }
~~~

Optional interactive geometry check from the same clone. The original mesh captures used the companion toolkit. This local viewer labels the density and cell count.

~~~powershell
foreach ($d in 1..3) { & $py $driver view_mesh --level $d }
~~~

### 3. Solve and compare

The following block starts the expensive work. Adjust the thread count for your processor. Rerun the solve command with `--resume` to validate and reuse completed levels. Interrupted levels restart. Keep source and meshes unchanged.

~~~powershell
& $py -u $driver solve --solve --levels 1 2 3 --resume --threads 8 --every 10
if ($LASTEXITCODE) { throw "Solve failed" }
& $py -u $driver shear_average --refresh --workers 4
$code = $LASTEXITCODE
if ($code -notin 0,2 -or !(Test-Path "$dest\study.json")) { throw "Comparison failed" }
$study = Get-Content "$dest\study.json" -Raw | ConvertFrom-Json
$study | Select-Object status, verification, verified_pass
if ($code -eq 2 -and $study.status -ne "FAIL") { throw "Inspect comparison output" }
~~~

The reference run printed **Three-density project screen FAIL** and left verification pending. Exit 2 with a newly published failing study is a numerical result. Inspect any traceback, missing report or unexpected status before continuing. Preserve the original JSON, NPZ, CSV and common-grid evidence together.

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

## Verification

Check the cell counts, load, peak legends and both comparison pairs. A successful export confirms rendering only. The three-density screen, supplemental checks and independent replay are distinct. A new run should retain its own revision, dependency versions and reports. Never mix evidence across runs.

Related projects include [HermiteStructural](https://github.com/cognitiveforge630/HermiteStructural) for element research and [FEMPyVistaUnstructuredGrid](https://github.com/cognitiveforge630/FEMPyVistaUnstructuredGrid) for optional mesh inspection. With the same mesh environment variable, run `python -m tools.view_micromesh micromesh_density1_yz_refined_bc.vtk` from that toolkit to inspect the beam and stub. Substitute 2 or 3 for the other densities.
