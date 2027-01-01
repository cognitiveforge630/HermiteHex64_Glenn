$ErrorActionPreference = 'Stop'
$src = Join-Path $env:FEM_HEX64_OUTPUT_ROOT 'redwood_1500\yz_refined'
$dest = Join-Path $PSScriptRoot 'docs\images'
$stress = @(); $qoi = @()
foreach ($d in 1..3) { foreach ($f in @('von_mises','compression','tension','shear')) { $stress += "D${d}_${f}_psi.png" } }
foreach ($d in 2..3) { foreach ($f in @('tension','compression','shear')) { $qoi += "D$($d-1)_D${d}_${f}.png" } }
foreach ($n in ($stress + $qoi)) { if (!(Test-Path -LiteralPath (Join-Path $src $n))) { throw "Missing image: $n" } }
New-Item -ItemType Directory -Force -Path $dest | Out-Null
foreach ($n in ($stress + $qoi)) { Copy-Item -LiteralPath (Join-Path $src $n) -Destination (Join-Path $dest $n) -Force }
$readme = Join-Path $PSScriptRoot 'README.md'
$text = [IO.File]::ReadAllText($readme)
$text = $text.Replace('Stress PNG gallery pending transfer from the external output directory.', (($stress | ForEach-Object { "![$_] (docs/images/$_)".Replace('] (', '](') }) -join "`n`n"))
$text = $text.Replace('QoI PNG gallery pending transfer from the external output directory.', (($qoi | ForEach-Object { "![$_] (docs/images/$_)".Replace('] (', '](') }) -join "`n`n"))
[IO.File]::WriteAllText($readme,$text,(New-Object System.Text.UTF8Encoding($false)))
Write-Host '18 images copied. Inspect every image for privacy before publication.'
