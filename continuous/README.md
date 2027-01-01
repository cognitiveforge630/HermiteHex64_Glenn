# Hex64 continuous Uy trial | D1 to D2

Output paths are relative to [FEM_HEX64_OUTPUT_ROOT](../README.md#output-directory). Refined files are in `continuous/yz_refined`.

The parent workspace retains the nodal baseline. This variant fixes Uy and its X, Z and XZ derivatives on Y = 0 and 8 for −1 ≤ Z ≤ 0. Normal derivatives remain free there. The rear clamp, meshes and loads are unchanged. The polynomial face trace is zero. The transition at Z = 0 remains abrupt.

Both solves converged in 173 and 203 iterations. The pointwise screen **failed**. Of 98,304 beam elements, 576 failed shear and 148 each failed tension and compression. All axial failures fall inside the shear set. The baseline had 924 failing cells. 348 cleared and none newly failed. All remaining failures lie in the first inch and within one inch of either outer Y face. The screen uses the original 3 psi floor and 2% limit.

From this directory run `python view_qoi.py` to inspect the three maps or `python review.py` to compare element IDs with the parent baseline. Run `.\run_study.ps1 -Through 2 -Threads 20 -Every 10` to reuse validated checkpoints and repeat comparison. For fresh solves use `python -u solve.py --solve --levels 1 2 --threads 20` followed by `python compare.py --pair 2`. No D3 was run.
