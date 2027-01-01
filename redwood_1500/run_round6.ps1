param([switch]$Full, [ValidateRange(1,22)][int]$Workers=4)
$ErrorActionPreference = 'Stop'
$previousOutput = $env:FEM_HEX64_OUTPUT_ROOT
$previousMesh = $env:HEX64_MESH
Push-Location (Split-Path -Parent $PSScriptRoot)
try {
    if (!$env:FEM_HEX64_OUTPUT_ROOT) {
        $env:FEM_HEX64_OUTPUT_ROOT = [Environment]::GetEnvironmentVariable('FEM_HEX64_OUTPUT_ROOT','User')
    }
    if (!$env:FEM_HEX64_OUTPUT_ROOT) {
        $project = (Get-Location).Path
        $env:FEM_HEX64_OUTPUT_ROOT = "${project}_Outputs"
    }
    $env:HEX64_MESH = 'refined'
    & python -m pytest -q test_round6.py
    if ($LASTEXITCODE) { throw 'Round 6 targeted regressions failed' }
    if (!$Full) { return }
    $results = & python .\output_paths.py redwood_1500
    if ($LASTEXITCODE) { throw 'Invalid output path' }
    foreach ($level in 1..3) {
        if (!(Test-Path -LiteralPath (Join-Path $results "D$level.npz") -PathType Leaf)) { throw "Missing D$level checkpoint" }
    }
    & python -m pytest -q
    if ($LASTEXITCODE) { throw 'Full regression suite failed' }
    & python .\redwood_1500\solve.py
    if ($LASTEXITCODE) { throw 'Redwood mesh preflight failed' }
    & python -u .\redwood_1500\shear_average.py --refresh --workers $Workers
    if ($LASTEXITCODE) { throw 'Comparison failed or outside project limits' }
    & python -u .\redwood_1500\audit_round6.py --full
    if ($LASTEXITCODE) { throw 'Stored-field replay requires review' }
} finally {
    $env:FEM_HEX64_OUTPUT_ROOT = $previousOutput
    $env:HEX64_MESH = $previousMesh
    Pop-Location
}
