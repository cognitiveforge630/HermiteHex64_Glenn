param([ValidateRange(1,3)][int]$Through=3,[int]$Threads=12,[int]$Every=10)
$env:HEX64_MESH="refined"
$ErrorActionPreference = 'Stop'
Push-Location -LiteralPath $PSScriptRoot
try {
    $outputScript = Join-Path $PSScriptRoot "../output_paths.py"
    $resultDir = & python $outputScript continuous --create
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
    } finally { Stop-Transcript }
} finally { Pop-Location }
