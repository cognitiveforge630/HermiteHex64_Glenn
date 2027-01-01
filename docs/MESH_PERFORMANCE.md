# Mesh generation performance audit (development branch)

This changes mesh generation and restart orchestration, not the solver, its
quintic spring taper, 1500 lbf load, stress recovery, coverage rules, or the
zero-screen comparison denominator of 17 psi and inclusive 2% limit.

| Stage | Audit and change |
|---|---|
| Merge | Retain PyVista merge and exact zero-tolerance interface so original IDs do not change. Add timing/heartbeat. |
| Winding | Replace per-cell VTK calls and scalar corner sorting with bounded 16,384-cell NumPy batches. |
| Gauss checks | Evaluate all eight Jacobians per cell; same tolerance, finite/positive determinant checks, scalar reference near the threshold. Optional Numba parallel corner indexing; no fastmath. |
| Connectivity | Verify the complete Cartesian lattice, every node, cell slot and all eight corner IDs, region/interface placement. This proves incidence of every face, including the shared plane. Keep the explicit face-incidence audit for other admissible layouts. |
| Redundant check | Only skip duplicate in-process winding after comparing exact SHA-256 of ordered points, connectivity, cell offsets and types to the reconstructed checked grid. Loads from external files still validate. |
| Dirichlet | Keep the already-vectorized masks and values; report timings. |
| VTK export | Keep binary export, reread and comparison of coordinates, connectivity, types, offsets, Jacobians and required data; add timing. |
| Hermite import | Retain original reader and nested-parent validation; report elapsed time. |
| Resume | Staging per density; publish final VTK and completion marker without overwriting. Validate SHA-256, pinned generator revision, geometry recipe, library versions, expected counts and nested geometry before reuse. |

Measured stages show start, five-second progress and completion. Winding
and Cartesian corner checks display completed cells, percentage, rate and
ETA based on actual work. Opaque operations show elapsed-time heartbeats;
ETA is not fabricated. Parent subprocess heartbeat remains active even
during blocking VTK work.

## Short tests

Python 3.12, NumPy 2.3.5, PyVista 0.49.3, VTK 9.3.1 on Linux.
The 4,096-cell scalar/array kernel benchmark checked 32,768 Gauss points.

| Test | Before | After |
|---|---:|---:|
| Scalar vs NumPy winding/Gauss kernel | 1.6950 s | 0.0318 s (53.3x) |
| Scalar vs four-thread Numba (warm) | 1.6555 s | 0.0276 s (60.0x) |
| 1,920-cell VTK generator and BC CLI, total | 4.70 s | 2.58 s (1.82x) |

Numba warm-up took 1.741 s, so NumPy is the default. For the VTK fixture,
coordinates, IDs, topology, offsets, fields, region tags, BC data and
Jacobian arrays matched exactly. The refined D1 mesh-only run produced
14,400 beam / 17,856 total cells and 20,979 nodes; its next run reused
the verified mesh and revalidated the imported mesh. The kernel, bad
geometry and region-tag tests, completion-marker tests, startup tests,
and regularization synthetic tests passed. D2/D3 and actual FEM solves
were not run in this audit. Do not extrapolate kernel speedup to D3.

## Windows mesh-only benchmark

From the existing consolidated Git checkout, with no unsaved changes:

~~~powershell
$repo = "C:\Users\erics\repos\2026_12_22_1_PyHermiteStructural\HermiteHex64_Glenn-main"
Set-Location $repo
git status --short
git fetch origin
git switch perf/mesh-generation
if ($LASTEXITCODE) { git switch --track origin/perf/mesh-generation }
if ($LASTEXITCODE) { throw "Branch switch failed" }
$py = ".\.venv\Scripts\python.exe"
if (!(Test-Path $py)) { python -m venv .venv }
& $py -m pip install -r requirements.txt
if ($LASTEXITCODE) { throw "Dependencies failed" }
& $py -m pytest -q test_mesh_completion.py test_redwood_startup.py test_regularized.py
if ($LASTEXITCODE) { throw "Preflight tests failed" }
$root = Join-Path $repo "outputs\regularized_mesh_perf"
New-Item -ItemType Directory -Force -Path $root | Out-Null
$log = Join-Path $root ("mesh_d1_d3_" + (Get-Date -Format yyyyMMdd_HHmmss) + ".log")
& $py -u .\run_regularized.py meshes --through 3 --root $root 2>&1 | Tee-Object -FilePath $log
if ($LASTEXITCODE) { throw "Mesh generation incomplete; inspect log and rerun same command" }
~~~

For a quick run first, use `--through 1` and then rerun with `--through 3`.
To test Numba instead, choose a **new** root and add `--mesh-numba --threads 20`.
Use a separate root for each timed cold run; reruns of a completed root
measure reuse, not generation. Do not launch the two full D3 runs
simultaneously. Send the log for review, including stage timings,
completed counts and verification messages. The command above performs
no FEM solves and does not touch old outputs or checkpoints.

An existing VTK without a matching completion record is not automatically
trusted. Leave the old root intact and generate into a new one. If a
crash occurs between publishing the final VTK and its marker, that root
fails closed; use a fresh root rather than deleting a file blindly.
The completion records are local integrity records, not digital signatures.
Use NTFS (or a filesystem supporting hard links) for atomic non-replacing
publication. After independent D3 verification, use the README's separate
`resume` command only when ready to run the actual FEM study.
