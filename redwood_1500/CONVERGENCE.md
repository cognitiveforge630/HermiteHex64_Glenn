# Textbook-based Redwood convergence and targeted refinement

Reference: Beer, Johnston, DeWolf and Mazurek, *Mechanics of Materials*, 6th ed.,
Chapter 6, §§6.1–6.5, printed pp. 382–391. The textbook's longitudinal x is our Z,
its vertical y is our Y, and its width z corresponds to our X (up to axis sign).
For a downward end load, the relevant transverse-section traction is in Y on an
XY section (normal Z), and its complementary shear is longitudinal Z on an XZ
plane (normal Y). Both are the symmetric component tau_yz = tau_zy.
A YZ side-elevation heatmap (normal X) shows the spatial distribution of that
component; it does not show shear traction acting on an X-normal plane.

## Criteria (unchanged)

- Primary pointwise quantities: tensile ZZ, compressive ZZ, absolute YZ shear.
  Retain the 3 psi floor and the <= 2% limit for **every** eligible one-sided
  location through both adjacent comparisons, including the common D3 grid and
  additional interior checks. Do not omit the clamp-adjacent beam or average
  away failures. Stub cells are solved but not part of the QoI comparisons.
- Keep signed YZ, XZ and resultant longitudinal shear as supplemental convergence
  diagnostics. Their pointwise failures must remain visible; they do not replace
  the primary criteria. Retain all existing material screens including resultant
  longitudinal shear and transverse principal compression.
- Equilibrium: the integral of tau_yz over a Z-normal section must carry the
  vertical load beyond the section; include gravity. The net horizontal shear
  from tau_xz should balance the horizontal load, here zero, though its local
  values need not vanish. These are physical checks, not alternate convergence
  criteria. Use the existing residual and integration checks; an independent
  section-resultant verification is a follow-up, not certified by this locator.
- Classical narrow rectangular beam reference (Eq. 6.12, tip load only):
  abs(tau_yz) = 3P/(2A) * (1 - ((Y-4)/4)^2). With P=1500 lbf and A=32 in^2,
  the peak is 70.3125 psi. Compare the width-averaged primary component as a
  further physical diagnostic; the 3D orthotropic model, b/h=0.5, gravity and
  end effects need not match the narrow isotropic solution pointwise.
- The textbook motivates parabolic loading and a support that allows shear
  deformation. It does not validate this model's particular springs.
  BUG-014 remains CURRENTLY TAKE NO ACTION. Do not alter the existing support,
  load, material law, stress interpolation or tolerance for this exercise.

## Locate the remaining failure before solving again

From the clone root in PowerShell, point to the exact mesh and output directories
used for the latest completed refresh, then run:

```powershell
python -u .\redwood_1500\locate_failures.py --view
```

Omit `--view` for a noninteractive run. Optionally pass `--output` with a new
directory name. The default creates a dated directory under the active
`redwood_1500/yz_refined/diagnostics` results. It never runs CG or overwrites
checkpoints, pair reports, study.json, or common_d3.gz. It requires the current
pair stamps and completed refresh artifacts; if they are stale, stop and
determine why before repeating the expensive refresh. It loads all three
verified fields, so budget memory and time for equilibrium checks.

The diagnostic validates the saved masks and original beam IDs, reconstructs
the failed one-sided physical locations, and re-evaluates their signed stresses.
The CSV preserves pair/component, fine element and sample ID, D1 parent ID,
inches, signed ZZ/YZ/XZ values and resultant shear. It also records each pair's
stored worst interior-change point (even if passing). The JSON includes the
failure bounding box, parent count, study status and a **planning-only**
candidate set of D1 axis subdivisions (one adjacent D1 interval on each side,
symmetric X/Y, coordinates already present in D2; no new axial stub splits).
PyVista shows failures, the original D1 parent cells, and the stub.

Use the actual mesh files: regenerated meshes may assign different original
element IDs. The diagnostic refuses inconsistent stamps, masks or point
decisions. It is not a substitute for the full independent replay.

## Next refinement

If failures are confined to a few D1 intervals, consider a conforming D1
axis-slab refinement, retaining original D2 and D3 checkpoints where the
new mesh is demonstrably nested. The candidate is an estimate, not a new
mesh or guaranteed improvement. The existing uniform 2x nested-refinement
validator intentionally rejects locally uneven ratios. Implement and test
an explicit nested-mesh comparison path before employing that candidate;
do not weaken the default validator. All production mesh generation and
tagging belong in the sibling FEMPyVistaUnstructuredGrid project. Changing
even a single cell invalidates its checkpoint. Re-solve the changed D1 in
a separate output directory, confirm unchanged D2/D3 mesh fingerprints,
regenerate all evidence, and perform full independent replay. If localized
D1 refinement cannot preserve proper density separation or model
equivalence, choose a new three-level mesh family instead.
