param([ValidateRange(1,3)][int]$Through=2,[int]$Threads=20,[int]$Every=10)
$env:HEX64_MESH="refined"
$ErrorActionPreference = 'Stop'
Push-Location -LiteralPath $PSScriptRoot
try {
    $outputScript = Join-Path $PSScriptRoot "../output_paths.py"
    $resultDir = & python $outputScript tapered --create
    if ($LASTEXITCODE -ne 0) { throw "Cannot prepare study outputs" }
    $transcript = ("hex64-{0}.log" -f (Get-Date -Format 'yyyyMMdd-HHmmss'))
    Start-Transcript -LiteralPath (Join-Path $resultDir $transcript)
    try {
        foreach ($level in 1..$Through) {
            & python -u solve.py --solve --levels $level --threads $Threads --every $Every --resume
            if ($LASTEXITCODE -ne 0) { throw "D$level solve failed" }
        }
        if ($Through -eq 1) { return }
        if ($Through -eq 2) { & python -u compare.py --pair 2 } else { & python -u compare.py }
        if ($LASTEXITCODE -ne 0) { throw "Comparison failed to run" }
        if ($Through -eq 2) {
            $baseline = & python $outputScript continuous
            if ($LASTEXITCODE -ne 0) { throw "Cannot locate baseline" }
            if (Test-Path -LiteralPath (Join-Path $baseline "D1_D2.npz")) {
                & python -u review.py
                if ($LASTEXITCODE -ne 0) { throw "Baseline review failed" }
            }
            & python -u view_qoi.py --save
            if ($LASTEXITCODE -ne 0) { throw "Map export failed" }
        }
    } finally { Stop-Transcript }
} finally { Pop-Location }
