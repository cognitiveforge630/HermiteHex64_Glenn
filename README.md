# HermiteHex64_Glenn

> [!WARNING]
> **Machine-generated code — under construction and undergoing critical bug audits.**
>
> This code is machine-generated and remains under active development. It is currently being swept for critical bugs, numerical inconsistencies, and regression defects. Previously discovered issues and patches are tracked in the [root bug-report index](BUG_REPORTS.md). Do not rely on these programs for production structural engineering or safety-critical decisions without independent verification.

See [Bug Reports, Patches, and Verification](BUG_REPORTS.md) for the status ledger and links to GitHub issues.

## Related HermiteStructural Repositories

These three repositories form part of the HermiteStructural finite element research and development project.

| Repository | Description |
|---|---|
| [HermiteStructural](https://github.com/cognitiveforge630/HermiteStructural) | Core finite element architecture, Hermite and Lagrange element formulations, derivative recovery, and structural analysis research. |
| [HermiteHex64_Glenn](https://github.com/cognitiveforge630/HermiteHex64_Glenn) | Full tensor-product Hermite Hex64 formulation with 24 DOFs per unconstrained nodal support, matrix-free solving, and NASA Glenn-inspired mesh convergence studies. |
| [FEMPyVistaUnstructuredGrid](https://github.com/cognitiveforge630/FEMPyVistaUnstructuredGrid) | Hexahedral mesh generation, refinement, FEM winding-order verification, boundary-condition tagging, and PyVista visualization. |

**Redwood cantilever — three-density convergence study | 2026-12-27 | RC1 (provisional)**

This research build is under construction. The reported study passes the project's NASA Glenn-inspired 2% convergence screen at every eligible sampled beam location across three mesh densities. This is not NASA certification, a continuous-domain error bound, or a certified structural design. Further independent formulation and bug audits remain appropriate.

## Contents

[Setup](#setup) · [Mesh generation](#mesh-generation) · [Boundary conditions](#boundary-conditions) · [Formulation and solve](#formulation-and-solve) · [Convergence](#convergence) · [Stress views](#stress-views) · [QoI views](#qoi-views) · [Verification](#verification)

## Setup

Keep the companion `FEMPyVistaUnstructuredGrid` and this workspace side by side. Example Windows PowerShell installation location (no personal username required):

```powershell
$root = Join-Path $HOME "repos/2026_12_22_1_PyHermiteStructural"
Set-Location (Join-Path $root "FEMPyVistaUnstructuredGrid")
python -m pip install -r requirements.txt
$env:FEM_MICROMESH_ROOT = Join-Path $root "FEMPyVistaUnstructuredGrid_Outputs"
$env:FEM_HEX64_OUTPUT_ROOT = Join-Path $root "HermiteHex64_Glenn_Outputs"
New-Item -ItemType Directory -Force -Path $env:FEM_MICROMESH_ROOT,$env:FEM_HEX64_OUTPUT_ROOT
```

See the companion toolkit README in the sibling workspace. [Open the mesh toolkit on GitHub](https://github.com/cognitiveforge630/FEMPyVistaUnstructuredGrid). Generated meshes and numerical checkpoints remain outside both source trees.

## Checking a separate clone

Run `python preflight.py` from the clone. It checks for all three refined, boundary-tagged VTK files before running the complete test suite and both solver plans. It never starts a production solve. The root suite runs the Redwood tests in a subprocess, including `test_repairs.py` and `test_coverage.py`.

The helper uses `--mesh-root` first, then `FEM_MICROMESH_ROOT`. With neither set it looks for a single complete `FEMPyVistaUnstructuredGrid_Outputs` directory beside the clone or one folder deeper. It refuses ambiguous sets. To keep the selected path in a PowerShell session for later commands, use

```powershell
$mesh = python preflight.py --locate-only
if ($LASTEXITCODE -ne 0) { throw "Select the mesh directory first." }
$env:FEM_MICROMESH_ROOT = $mesh
python preflight.py
```

For a different location use `python preflight.py --mesh-root "C:\absolute\path\to\meshes"`. A new clone does not include generated VTK files.

## Mesh generation

The beam occupies X=0–4, Y=0–8, Z=0–12 inches; the stub extends to Z=−3 inches. The production meshes are Cartesian, with 2:1 maximum cell aspect ratio. From the mesh toolkit root, generate the following meshes in a fresh output directory (do not overwrite existing checkpoint-associated meshes).

```powershell
foreach ($d in 1..3) {
    $f = [int][math]::Pow(2,$d-1)
    python -m tools.micromesh_gen --dimensions 4 8 12 --divisions (8*$f) (32*$f) (48*$f) --stub-length 3 --stub-divisions (8*$f) (32*$f) (12*$f) --output "micromesh_density${d}_yz_refined.vtk"
    if ($LASTEXITCODE -ne 0) { throw "Mesh generation failed" }
    python -m tools.micromesh_dirichlet "micromesh_density${d}_yz_refined.vtk" --release-depth 1 --output "micromesh_density${d}_yz_refined_bc.vtk"
    if ($LASTEXITCODE -ne 0) { throw "Boundary tagging failed" }
    python -m tools.view_fem_winding "micromesh_density${d}_yz_refined_bc.vtk" --audit-only
    if ($LASTEXITCODE -ne 0) { throw "Winding audit failed" }
}
```

These direct-generation parameters match the inspected production geometry. Exact ordering/fingerprint equivalence with historical meshes has not been demonstrated; freshly generated meshes may require fresh solves.

| Density | Beam divisions | Stub divisions | Beam cells | Total cells | Geometric nodes |
|---|---|---|---:|---:|---:|
| D1 | 8 × 32 × 48 | 8 × 32 × 12 | 12,288 | 15,360 | 18,117 |
| D2 | 16 × 64 × 96 | 16 × 64 × 24 | 98,304 | 122,880 | 133,705 |
| D3 | 32 × 128 × 192 | 32 × 128 × 48 | 786,432 | 983,040 | 1,025,937 |

### Density 1

![D1 production mesh](docs/images/02_density1_mesh.png)

### Density 2

![D2 production mesh](docs/images/03_density2_mesh.png)

### Density 3

![D3 production mesh](docs/images/04_density3_mesh.png)

Inspect each mesh with `python -m tools.view_micromesh micromesh_density1_yz_refined_bc.vtk` (replace density as needed). Inspect element winding with:

```powershell
python -m tools.view_fem_winding micromesh_density1_yz_refined_bc.vtk --cell 42
```

![Selected Hex8 element winding PASS](docs/images/08_fem_winding.png)

Mesh screenshot density labels follow the prior archive assignment and should be checked against the original viewer commands.

## Boundary conditions

The geometric VTK tags fix all six conventional nodal flags below Z=−1. In the final inch of the stub, only Uy on the two outer Y faces is tagged fixed; the other flags are free. The beam is unrestrained by these tags.

| Geometric node classification | D1 | D2 | D3 |
|---|---:|---:|---:|
| All six fixed | 2,376 | 17,680 | 136,224 |
| Uy only | 90 | 306 | 1,122 |
| Free | 15,651 | 115,719 | 888,591 |

```powershell
foreach ($d in 1..3) {
    python -m tools.view_micromesh "micromesh_density${d}_yz_refined_bc.vtk" --bc
}
```

> \* **Tapered springs.** The D1 view below shows the tapered springs we used to meet the 2% QoI convergence criterion across D1–D3. Red cubes mark fully fixed nodes. The coils represent distributed Y-direction springs on the top and bottom faces of the stub. Their stiffness decreases from 97.9 kip/in³ at Z = −1 in to zero at the beam interface (cyan). The solver applies no Y-only fixed restraints.

![D1 solver view showing the fixed stub and tapered springs on both bearing faces](docs/images/d1_tapered_springs.png)

The following views show the geometric boundary tags in the VTK inputs.

![D1 geometric boundary tags](docs/images/05_density1_dirichlet.png)

![D2 geometric boundary tags](docs/images/06_density2_dirichlet.png)

![D3 geometric boundary tags](docs/images/07_density3_dirichlet.png)

The actual Redwood solver fixes all Hermite unknowns at supports below Z=−1 and uses a distributed bilateral Y-bearing stiffness on the outer Y faces over −1 ≤ Z ≤ 0, tapering smoothly to zero at the beam interface. Its cubic ramp is proportional to t²(3−2t), with t=−Z/(1 inch) in that band. Quarter-domain symmetry constraints are also applied. See [support formulation](redwood_1500/hex64.py). The observed convergence supports the effectiveness of this treatment for this study, but does not prove mathematically perfect or universally applicable boundary conditions.

## Formulation and solve

The tensor-product Hermite Hex64 formulation uses 64 supports per brick, 24 unknowns per support (three displacement values and seven physical derivative types per component), and 1,536 local unknowns. It uses a matrix-free preconditioned conjugate-gradient solver, not nearest-neighbor derivative recovery. The orthotropic Redwood model uses Z parallel to grain, 1,500 lbf downward parabolic tip traction and gravity (0.0174 lbf/in³).

See [basis](redwood_1500/basis.py), [element operator](redwood_1500/hex64.py), [mesh reader](redwood_1500/mesh.py), [solver](redwood_1500/solve.py), and [study guide](redwood_1500/README.md).

```powershell
Set-Location (Join-Path $root "HermiteHex64_Glenn")
python -m pip install -r requirements.txt
$env:HEX64_MESH = "refined"
Push-Location .\redwood_1500
python solve.py
Pop-Location
.\redwood_1500\run_study.ps1 -Through 3 -Threads 20 -Every 10
```

The launcher verifies and reuses compatible checkpoints; otherwise it solves the requested densities. The recorded final run reused all three fields and recomputed both comparisons. D3 has 560,175,000 free unknowns; the estimated working budget is about 34 GiB, not a guaranteed maximum. Adjust thread count to hardware. A fresh solve may take many hours.

## Convergence

**Historical pairwise result.** The study reported zero failed beam elements in both comparisons. The [additional validation checks](redwood_1500/README.md#additional-validation-in-the-follow-up-revision) have not been run on the production fields. Each fine beam cell contributes 1,387 one-sided locations per QoI. Both readings are retained if either magnitude reaches 3 PSI. Only locations below 3 PSI on both meshes are excluded by the eligibility floor; this is a numerical-noise screening policy, not proof that every excluded value is noise. The stub is excluded. No clamp exemption and no averaging override are used. The maximum relative change from the coarse field must be ≤2% at every eligible location.

| QoI | D1 → D2 maximum | D2 → D3 maximum | Result |
|---|---:|---:|---|
| Axial tension | 0.633284% | 0.321930% | PASS |
| Axial compression | 0.633284% | 0.321930% | PASS |
| Absolute YZ shear | 1.929689% | 1.033907% | PASS |

| Coverage | D1 → D2 | D2 → D3 |
|---|---:|---:|
| Fine beam cells | 98,304 | 786,432 |
| Scheduled samples per QoI | 136,347,648 | 1,090,781,184 |
| Eligible tension samples | 65,118,416 | 521,002,620 |
| Eligible compression samples | 65,118,416 | 521,002,620 |
| Eligible shear samples | 133,940,780 | 1,070,883,348 |
| Failed cells | 0 | 0 |

Total scheduled sample-component comparisons: 3,681,386,496. This covers 100% of beam elements at the scheduled locations, not every point of the continuous domain or every stress tensor component as a convergence QoI.

| D3 sampled material quantity | PSI | Selected reference (PSI) |
|---|---:|---:|
| Axial tension | 543.2212 | 625 |
| Axial compression | 543.2212 | 1,100 |
| Longitudinal shear resultant | 70.3153 | 160 |
| Transverse principal compression | 11.1534 | 425 |
| Transverse principal tension | 11.1534 | Unrated |

All rated sampled quantities pass the selected reference screen. These are not ultimate strengths or certified allowable loads. See [material reference](https://getredwood.com/wp-content/uploads/2024/07/2022-Structural-Design-Values.pdf).

## Stress views

From the solver root, export all four PNGs per density (off-screen rendering):

```powershell
foreach ($d in 1..3) { python -u .\redwood_1500\view_psi.py --level $d }
```

New Redwood exports sample 1,387 locations per beam element, including all 64 Hermite supports. Shear images show absolute YZ stress. Von Mises is visualization only. The historical table and images below used only the 64 supports. They have not been regenerated with the expanded viewer.

| Density | von Mises | Compression | Tension | Absolute YZ shear |
|---|---:|---:|---:|---:|
| D1 | 536.7447 | 536.9830 | 536.9830 | 70.3125 |
| D2 | 540.2131 | 541.0339 | 541.0339 | 70.3142 |
| D3 | 542.6336 | 543.2212 | 543.2212 | 70.3153 |

All values in PSI. The current viewer scales each image independently. See [viewer source](redwood_1500/view_psi.py).

![D1_von_mises_psi.png](docs/images/D1_von_mises_psi.png)

![D1_compression_psi.png](docs/images/D1_compression_psi.png)

![D1_tension_psi.png](docs/images/D1_tension_psi.png)

![D1_shear_psi.png](docs/images/D1_shear_psi.png)

![D2_von_mises_psi.png](docs/images/D2_von_mises_psi.png)

![D2_compression_psi.png](docs/images/D2_compression_psi.png)

![D2_tension_psi.png](docs/images/D2_tension_psi.png)

![D2_shear_psi.png](docs/images/D2_shear_psi.png)

![D3_von_mises_psi.png](docs/images/D3_von_mises_psi.png)

![D3_compression_psi.png](docs/images/D3_compression_psi.png)

![D3_tension_psi.png](docs/images/D3_tension_psi.png)

![D3_shear_psi.png](docs/images/D3_shear_psi.png)

## QoI views

```powershell
python .\redwood_1500\view_qoi.py all --level 2 --save
python .\redwood_1500\view_qoi.py all --level 3 --save
```

Omit `--save` to open interactive windows. The existing viewer uses 50% translucent facets, a 0–2% scale, gray for cells with no eligible samples, and yellow for failed cells. All six exported views reported zero failures. The stub is wireframe-only. See [QoI viewer](redwood_1500/view_qoi.py). Bright green wireframes and translucent PSI facets are planned styling improvements, not current verified features.

![D1_D2_tension.png](docs/images/D1_D2_tension.png)

![D1_D2_compression.png](docs/images/D1_D2_compression.png)

![D1_D2_shear.png](docs/images/D1_D2_shear.png)

![D2_D3_tension.png](docs/images/D2_D3_tension.png)

![D2_D3_compression.png](docs/images/D2_D3_compression.png)

![D2_D3_shear.png](docs/images/D2_D3_shear.png)

## Verification

The final launcher reported `Three-density project screen PASS`. Retain the paired JSON, NPZ and CSV evidence and `study.json` together in the external output directory. See [bug register](bugs_report/BUG_REGISTER.md) and [verification notes](bugs_report/VERIFICATION.md).

```powershell
.\redwood_1500\run_round6.ps1 -Full -Workers 4
```

The independent replay is computationally expensive. No claim of NASA approval is made. Keep generated outputs, private archives, personal paths and Git identity metadata out of the public release. Complete publication privacy verification remains pending.
