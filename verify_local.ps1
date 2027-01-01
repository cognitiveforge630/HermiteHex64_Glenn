# Run the longer checks manually. Neither mode starts a production solve.
[CmdletBinding()]
param(
    [switch]$Replay,
    [string]$Python = "python",
    [string]$MeshRoot = $env:FEM_MICROMESH_ROOT,
    [string]$CheckpointRoot = "$PSScriptRoot\..\HermiteHex64_Glenn_D1YZ_Outputs",
    [ValidateRange(1,22)][int]$Workers = 4,
    [ValidateSet("All","Pairs","D1D2","D2D3","Common","Audit")][string]$Stage = "All",
    [string]$ResumeRoot
)
$ErrorActionPreference = "Stop"
$names = "FEM_MICROMESH_ROOT","FEM_HEX64_OUTPUT_ROOT","HEX64_MESH","HEX64_NESTED"
$prior = @{}
foreach ($key in $names) { $prior[$key] = [Environment]::GetEnvironmentVariable($key) }
$exe = (Get-Command $Python -CommandType Application | Select-Object -First 1).Source
function Invoke-CheckedPython {
    & $exe @args
    if ($LASTEXITCODE -ne 0) { throw "Python failed ($LASTEXITCODE) running $args" }
}
Push-Location $PSScriptRoot
try {
    if (!$MeshRoot) {
        $MeshRoot = if ($Replay) { "..\FEMPyVistaUnstructuredGrid_D1YZ_Outputs" }
                    else { "..\FEMPyVistaUnstructuredGrid_Outputs" }
    }
    $env:FEM_MICROMESH_ROOT = (Resolve-Path -LiteralPath $MeshRoot).Path
    $env:HEX64_MESH = "refined"
    $env:HEX64_NESTED = if ($Replay) { "1" } else { "0" }
    if (!$Replay -and ($ResumeRoot -or $Stage -ne "All")) { throw "ResumeRoot and Stage require -Replay" }
    if (!$ResumeRoot -and $Stage -in "D2D3","Common","Audit") { throw "This stage requires -ResumeRoot from an earlier run" }
    if ($ResumeRoot) {
        $run = (Resolve-Path -LiteralPath $ResumeRoot).Path
    } else {
        $run = Join-Path $PSScriptRoot ("outputs\check-" + (Get-Date -Format "yyyyMMdd-HHmmss-fff"))
        New-Item -ItemType Directory -Path $run | Out-Null
    }
    $env:FEM_HEX64_OUTPUT_ROOT = $run
    Invoke-CheckedPython -m pip check
    Write-Host "Mesh input $env:FEM_MICROMESH_ROOT"
    Write-Host "Run output $run"
    if (!$Replay) {
        Invoke-CheckedPython -m pytest -q
        Invoke-CheckedPython solve.py
    } else {
        $driver = ".\redwood_1500\reproduce.py"
        $relative = "redwood_1500\yz_refined"
        $dest = Join-Path $run $relative
        $source = Join-Path $CheckpointRoot $relative
        if (!$ResumeRoot) {
            Invoke-CheckedPython $driver solve
            foreach ($d in 1..3) {
                Copy-Item -LiteralPath (Join-Path $source "D$d.npz") -Destination $dest
            }
        } else {
            foreach ($d in 1..3) {
                if (!(Test-Path -LiteralPath (Join-Path $dest "D$d.npz") -PathType Leaf)) { throw "Missing resumed checkpoint D$d" }
            }
        }
        if ($Stage -in "All","Pairs","D1D2","D2D3") {
            $levels = if ($Stage -eq "D1D2") { @(2) } elseif ($Stage -eq "D2D3") { @(3) } else { @(2,3) }
            foreach ($level in $levels) {
                $started = [DateTime]::UtcNow
                & $exe -u $driver shear_average --pair $level --pairs-only --workers $Workers
                $code = $LASTEXITCODE
                if ($code -notin 0,2) { throw "Pair comparison failed ($code)" }
                $pair = Join-Path $dest "D$($level-1)_D$level.json"
                if ((Get-Item -LiteralPath $pair).LastWriteTimeUtc -lt $started) { throw "No freshly published pair report" }
                $report = Get-Content -Raw -LiteralPath $pair | ConvertFrom-Json
                if (($code -eq 0 -and $report.status -ne "PASS") -or
                    ($code -eq 2 -and $report.status -notin "FAIL","INSUFFICIENT_DATA")) { throw "Inconsistent pair status" }
                Write-Host "Retained completed pair evidence: $pair"
            }
            if ($Stage -ne "All") {
                Write-Host "Pair work only; common validation and full replay have not run. ResumeRoot: $run"
                return
            }
        }
        $file = Join-Path $dest "study.json"
        if ($Stage -in "All","Common") {
            $started = [DateTime]::UtcNow
            & $exe -u $driver shear_average --finalize --workers $Workers
            $code = $LASTEXITCODE
            if ($code -notin 0,2) { throw "Common-grid comparison failed ($code)" }
            if ((Get-Item -LiteralPath $file).LastWriteTimeUtc -lt $started) { throw "No freshly published study report" }
            $study = Get-Content -Raw -LiteralPath $file | ConvertFrom-Json
            if ($study.verification -ne "PENDING" -or $study.verified_pass) { throw "Unexpected new-study verification status" }
            if (($code -eq 0 -and $study.status -ne "PASS") -or
                ($code -eq 2 -and $study.status -notin "FAIL","INSUFFICIENT_DATA")) { throw "Inconsistent study status" }
            if ($Stage -eq "Common") {
                Write-Host "Common evidence saved; independent replay pending. ResumeRoot: $run"
                return
            }
        }
        Invoke-CheckedPython -u .\redwood_1500\audit_round6.py --full --workers $Workers
        $study = Get-Content -Raw -LiteralPath $file | ConvertFrom-Json
        $study | Select-Object status,verification,verified_pass,status_scope | Format-List
        Write-Host "The legacy project screen and replay status do not replace the individual QoI decisions above."
        Write-Host "Retain $file and its companion evidence."
        if ($study.verification -ne "VERIFIED") { throw "Replay incomplete" }
        if ($study.status -ne "PASS") { exit 2 }
    }
} finally {
    foreach ($key in $names) { [Environment]::SetEnvironmentVariable($key,$prior[$key]) }
    Pop-Location
}
