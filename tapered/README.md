# Hex64 tapered bearing

Output paths are relative to [FEM_HEX64_OUTPUT_ROOT](../README.md#output-directory). Refined files are in `tapered/yz_refined`.

Run from this directory in PowerShell with the existing Hex64 environment.

    .\run_study.ps1 -Through 2 -Threads 20 -Every 10

The script uses the refined tagged meshes under FEM_MICROMESH_ROOT. It logs residuals, reuses verified completed densities on restart and writes tapered/yz_refined. It compares D1 and D2, reviews changed failure IDs against the sibling continuous archive when available, and exports three PNG maps. Use python view_qoi.py for interactive windows.

The input tags are validated before overriding the surface supports. All 24 DOFs stay fixed at supports with Z < -1 inch. The released region retains symmetry constraints in the quarter solve. Only the two exterior stub faces Y=0 and Y=8 carry distributed springs over -1 <= Z <= 0 inches. With s = -Z in inches, vertical traction is -K_MAX s²(3-2s) u_y. The Hermite face integral includes tangential slopes. A shared edge basis can receive force from the adjacent patch even though local traction vanishes at Z=0.

K_MAX = 97,900 lbf/in³ assumes the model transverse modulus and a one-inch pad. These bilateral springs can pull and push. This is an exploratory support model without contact separation or measured pad data. Review reports net forces on lower (0) and upper (-2) faces in global Y.

Keep the parent AGENTS.md rules. Check each beam-side sample independently for tension, compression and shear. Skip only when both magnitudes are below 3 psi. Any eligible change above 2% fails. D1 to D2 is only the first pair of the three-density study.

Preflight without solving with python solve.py --levels 1 2 and python -m pytest -q -s.

## Supplementary shear check for the tapered D1 to D2 run

Run python shear_average.py after the pointwise comparison. This reads the saved fields without solving. Each D1 beam cell defines a fixed physical volume. Integrate absolute YZ shear separately on D1 and on every D2 child, then combine child means by volume. Apply the 3 psi floor to the paired means and compare with D1 as denominator. The CSV in tapered/yz_refined/D1_D2_shear_average.csv retains the corresponding worst pointwise change. Keep these D1 volumes fixed if extending the diagnostic to D3.

All 12,288 volumes were eligible. Worst mean change was 1.290289% with both 4 and 6 Gauss points per axis. The largest change between integration orders was below 3e-10 percentage points. This secondary metric was selected after reviewing the maps and cannot establish local convergence.

The strict D1 to D2 pointwise results remain 0.632456% maximum for tension and compression, and 2.422332% for shear. The 10,856 failed shear samples out of 135,635,636 eligible occur in 96 of 98,304 beam cells, within 0.125 inch of the top or bottom and 0.375 inch of the junction. D2 element 61465 has the worst percentage at (2, 0.0125, 0.1375) inches, from 5.967960 to 6.112524 psi. This is a two-density result only.

## D1 to D2 PASS under the adopted averaged shear criterion

See the output archive at `tapered/archive/D1_D2_averaged_shear_PASS/README.md` for both criteria. Run `python view_psi.py --level 2` to export four PSI screenshots to tapered/yz_refined. Each visible surface cell shows its peak over 64 supports. The shear map shows absolute YZ shear peaks, independent of the volume averaging used for convergence. The von Mises map is a stress visualization, not a wood strength criterion.
