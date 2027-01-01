param([ValidateRange(2,3)][int]$Through=3,[int]$Threads=20,[int]$Every=10)
$ErrorActionPreference='Stop'
Push-Location $PSScriptRoot
$oldMesh=$env:HEX64_MESH
try {
    $env:HEX64_MESH='refined'
    $outputScript = Join-Path $PSScriptRoot "../output_paths.py"
    $resultDir = & python $outputScript redwood_1500 --create
    if ($LASTEXITCODE -ne 0) { throw "Cannot prepare study outputs" }
    $transcript = ("redwood-{0}.log" -f (Get-Date -Format yyyyMMdd-HHmmss))
    Start-Transcript -LiteralPath (Join-Path $resultDir $transcript)
    try {
        foreach ($i in 1..$Through) {
            Write-Host "1500 lbf plus gravity | D$i | target 1e-10"
            & python -u solve.py --solve --levels $i --threads $Threads --every $Every --resume
            if ($LASTEXITCODE) {throw "D$i solve failed"}
            if ($i -gt 1) {
                & python -u shear_average.py --pair $i
                if ($LASTEXITCODE -eq 2 -and (Test-Path -LiteralPath (Join-Path $resultDir "study.json"))) {throw "Study outside project limits. See study.json"}
                if ($LASTEXITCODE) {throw "D$i comparison error"}
                $r=Get-Content -LiteralPath (Join-Path $resultDir "D$($i-1)_D$i.json") -Raw | ConvertFrom-Json
                if (!$r.within_references -or !$r.qoi_pass) {throw "D$i outside project limits. Review the pair JSON before continuing."}
            }
        }
    } finally {Stop-Transcript}
} finally {$env:HEX64_MESH=$oldMesh; Pop-Location}
