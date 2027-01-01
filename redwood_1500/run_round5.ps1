param([switch]$Replay, [ValidateRange(0,22)][int]$Workers=6, [switch]$BenchmarkOnly)
$ErrorActionPreference = 'Stop'
$previousMesh = $env:HEX64_MESH
$previousOutput = $env:FEM_HEX64_OUTPUT_ROOT
Push-Location (Split-Path -Parent $PSScriptRoot)
try {
    if (!$env:FEM_HEX64_OUTPUT_ROOT) {
        $env:FEM_HEX64_OUTPUT_ROOT = [Environment]::GetEnvironmentVariable('FEM_HEX64_OUTPUT_ROOT','User')
    }
    if (!$env:FEM_HEX64_OUTPUT_ROOT) { throw 'Set FEM_HEX64_OUTPUT_ROOT first' }
    $env:HEX64_MESH = 'refined'
    $results = & python .\output_paths.py redwood_1500
    if ($LASTEXITCODE) { throw 'Invalid output root' }
    foreach ($level in 1..3) {
        $file = Join-Path $results "D$level.npz"
        if (!(Test-Path -LiteralPath $file -PathType Leaf)) { throw "Missing checkpoint $file" }
    }
    & python .\redwood_1500\activate_round5.py
    if ($LASTEXITCODE) { throw 'Activation stopped' }
    if ($BenchmarkOnly) {
        & python -u .\redwood_1500\bench_audit.py
        if ($LASTEXITCODE) { throw 'Kernel benchmark failed' }
        return
    }
    & python -m pytest -q
    if ($LASTEXITCODE) { throw 'Regression tests failed' }
    & python solve.py
    if ($LASTEXITCODE) { throw 'Mesh preflight failed' }
    & python -u .\redwood_1500\shear_average.py --refresh --workers $Workers
    $status = $LASTEXITCODE
    if ($status -notin @(0,2)) { throw 'Comparison failed. Check the traceback above.' }
    if ($Replay) {
        & python -u .\redwood_1500\audit_round5.py $results --full
        if ($LASTEXITCODE) { throw 'Replay requires review' }
    }
    Write-Host "Study report at $results\study.json"
    if ($status -eq 2) { throw 'Completed study outside project limits' }
} finally {
    $env:HEX64_MESH = $previousMesh
    $env:FEM_HEX64_OUTPUT_ROOT = $previousOutput
    Pop-Location
}
