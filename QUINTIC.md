# Quintic bearing and selective shear refinement

This branch changes the last inch of the stub to k/K = 10t³ − 15t⁴ + 6t⁵, with t = clamp(−z/1 in, 0, 1). Both endpoint slopes and curvatures vanish. Peak stiffness, fixed region, load, gravity and the D1-YZ baseline mesh stay the same. Ten Gauss points integrate the degree-19 bearing product. Run the three levels again in a fresh output directory. Keep cubic checkpoints separate.

## PowerShell from this branch

Use the README environment and dependencies with the companion generator available. For a fresh run use the following commands. To reuse the original tagged D1-YZ meshes, point FEM_MICROMESH_ROOT to their directory and omit the meshes command.

~~~powershell
$py = (Resolve-Path .\.venv\Scripts\python.exe).Path
$driver = ".\redwood_1500\reproduce.py"
$run = Join-Path $HOME "Redwood-Quintic-01"
$env:FEM_MICROMESH_ROOT = Join-Path $run "meshes"
$env:FEM_HEX64_OUTPUT_ROOT = Join-Path $run "outputs"
$env:HEX64_MESH = "refined"
$env:HEX64_NESTED = "1"
& $py .\redwood_1500\check_quintic_refinement.py
if ($LASTEXITCODE) { throw "Smoke check failed" }
& $py $driver meshes
if ($LASTEXITCODE) { throw "Mesh generation failed" }
& $py $driver solve --levels 1 2 3
if ($LASTEXITCODE) { throw "Planning failed" }
& $py -u $driver solve --solve --levels 1 2 3 --threads 8 --every 10 --resume
if ($LASTEXITCODE) { throw "Solve failed" }
$diagnostics = Join-Path $env:FEM_HEX64_OUTPUT_ROOT "redwood_1500\yz_refined\diagnostics"
foreach ($level in 2,3) {
    & $py -u $driver compare --pair $level --workers 6 --refine
    if ($LASTEXITCODE -eq 2 -and (Test-Path (Join-Path $diagnostics "D$($level-1)_D${level}_preview.vtu"))) { Write-Warning "D$level screen did not pass. Inspect pair JSON." }
    elseif ($LASTEXITCODE) { throw "Comparison failed" }
}
~~~

Under outputs/redwood_1500/yz_refined/diagnostics each pair produces a splits CSV and a preview VTU. Use fresh outputs and retain the associated pair JSON and stamp. Rebuild previews after any checkpoint change.

The CSV contains zero-based fine and coarse cell IDs and failed scheduled sample counts. A change strictly above 2% at any eligible one-sided point triggers a split. Either magnitude reaching 3 psi qualifies. The XZ comparison uses the existing supplemental double-precision calculation. YZ uses the primary threshold rechecks. Expanded interior and common-grid checks are separate. No averaging or neighbor expansion is applied.

Inspect split_mask in PyVista. Values 0, 1, 2 and 3 denote unchanged, X halves (XZ), Y halves (YZ) and four XY children respectively. Each preview is independent on its fine level, D2 or D3. The stub stays intact. Axis choice is a hypothesis to test.

## Remaining solver work

These are linear corner meshes for inspection. Local bisection introduces hanging nodes. The current tensor solver cannot consume these grids. Before solving them, implement local element assembly with Hermite trace constraints for values and derivatives, check symmetry and patch tests, and rebuild nested comparisons. Repeat both transitions and the full independent audit before assessing convergence.
