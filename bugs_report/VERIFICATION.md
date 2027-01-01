# Verification record — 2026-12-27

The [December 29 final audit](FINAL_AUDIT.md) supersedes the historical verification status below for the current local release candidate.

## Audit sequence

| Round | Evidence | Outcome |
|---|---|---|
| 1 | Five variant suites, 38 tests total; root collection errors | Individual suites passed; root collection failed |
| 2 | 15 root tests, 11 checkpoints, D1–D3 preflights (prior summary) | Passed (reported) |
| 3 | Five targeted tests (prior summary) | Passed (reported) |
| 4 | Eight targeted tests (prior summary); supplied full audit log | Full study PASS |
| 5 | 16 tests, 24 VTK/NumPy deprecation warnings, 114.26 s; supplied replay log | Both pointwise comparisons PASS; final independent replay conclusion not in supplied log |

## Numerical results

| QoI | R4 D1→D2 | R4 D2→D3 | R5 D1→D2 | R5 D2→D3 |
|---|---:|---:|---:|---:|
| Tension (%) | 0.633284 | 0.321930 | 0.633284 | 0.321930 |
| Compression (%) | 0.633284 | 0.321930 | 0.633284 | 0.321930 |
| Shear (%) | 1.929689 | 1.033907 | 1.929689 | 1.033907 |
| Failed cells | 0 | 0 | 0 | 0 |
| Material reference screen | PASS | PASS | PASS | PASS |
| Samples per component | 136,347,648 | 1,090,781,184 | 136,347,648 | 1,090,781,184 |

Round 4 reported zero shifted eligibility/failure changes, with four rechecked locations in D2→D3. Round 5 agrees to numerical precision; the symmetric worst-shear location differs in D1→D2. The highest reported sampled axial tension is 543.221181 psi against the configured 625 psi reference. Transverse tension is explicitly unrated. The material screen is not a complete failure criterion.

## Performance and storage (not bug closure)

Round 5 benchmark: 4,096 D2 cells per trial, excluding setup/I/O. Dense six BLAS threads: 412 cells/s; tensor workers 4: 1,105; 6: 1,458; 8: 1,191; 12: 720; 16: 610; 22: 466. All benchmark masks matched. Six workers selected (3.54× benchmark speedup). Full loops ended at 1,365 and 1,573 cells/s. No GPU acceleration demonstrated.

Output routing uses `FEM_HEX64_OUTPUT_ROOT` and the sibling `HermiteHex64_Glenn_Outputs` folder. Prior assistant reported workspace reduced from 5.50 GB to 18.85 MB; current filesystem not independently inspected for this report. Do not include checkpoint binaries in this documentation folder.

## Reproduction commands (historical)

Run from workspace root in PowerShell, using the corresponding archived source version. Do not overwrite production evidence during a regression run.

```powershell
python -u .\redwood_1500\audit_round4.py --full
.\redwood_1500\run_round5.ps1 -BenchmarkOnly
.\redwood_1500\run_round5.ps1 -Workers 6 -Replay
```

## Closure requirements

For each bug, attach exact patch/commit hash, changed functions, reproducer, expected failure before patch, passing result after patch, test command, date and reviewer. Preserve negative tests and verify all study variants. The supplied production logs support numerical continuity, not blanket closure of all defects. No new tests were run for this retrospective.
