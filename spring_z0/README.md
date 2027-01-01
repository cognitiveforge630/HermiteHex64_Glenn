# Full-plane redwood spring trial

Output paths are relative to [FEM_HEX64_OUTPUT_ROOT](../README.md#output-directory). Refined files are in `spring_z0/yz_refined`.

D1 to D2 failed the project screen. The continuous baseline had 576 failed cells. Replacing the Z=0 restraint with grounded Y springs across the whole section produced 3,696 failures including all 3,072 cells in the first 0.375 inches. Of the original failures 32 cleared and 3,152 new cells failed. No D3.

The prescribed model overrides the source VTK mask at Z=0. All four Uy trace constraints end strictly before zero. The last stub element can move between the final fixed support and zero. Each Z=0 support gets one bidirectional Y spring with k = 97,900 psi times its tributary area divided by an assumed 1-inch thickness. The total stiffness is 3,132,800 lbf/in on both grids. This is an added load path through the whole cross section, not a tapered outer bearing. Negative Z restraints otherwise match the continuous trial.

Run python review.py for the baseline comparison and python view_qoi.py for maps. The parent continuous results are required for review.py. Run .\run_study.ps1 -Through 2 -Threads 20 -Every 10 to reuse saved levels. For a fresh run use python -u solve.py --solve --levels 1 2 --threads 20 then python compare.py --pair 2.
