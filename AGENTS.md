# Rules for this cantilever study

Keep production mesh creation and refinement in the sibling generator. Always use the tagged VTK inputs and honor FEM_MICROMESH_ROOT. Keep original element and node IDs. Reject unsupported topology, geometry, material units, winding, support masks, invalid states and nonfinite stress. Never silently repair a mesh or reuse an incompatible state.

## Regularized Redwood study

The README path uses the quintic Y bearing and run_regularized.py. Retain all
coverage checks below. For this separate diagnostic evaluate all 16 quantities
with zero screening on both grids, using 100*abs(fine-coarse)/max(abs(coarse),17)
in psi and an inclusive 2% limit. Keep the original compare.screen rule intact.

## Original study criteria and shared coverage requirements

- Solve the entire model including the stub. Compare only region 0 cantilever cells. Preserve the beam side of Z = 0, every outer edge, tip, corner and interior location. No clamp exception.
- Compare D1 against D2 and D2 against D3. For each fine beam cell map its full closed 11 × 11 × 11 sample grid to the parent in physical space. Also include the 56 additional noncorner Hermite supports. Verify all 64 supports and all 1,387 distinct sample locations. Preserve each element side at a shared point. Do not average, deduplicate, substitute centroid values or compare cell peaks as a proxy.
- **A single omitted eligible point, node, element side or component is a critical bug.** Check the cell IDs, all beam node IDs, sample positions and exact visit counts. Missing data must invalidate the comparison. A failed convergence check with complete data is a study result.
- Check max(sigma_zz, 0), max(-sigma_zz, 0) and abs(tau_yz) independently.
- **The 3 psi noise floor is deliberate.** Ignore a component only if both magnitudes at that same point are strictly below 3 psi. Exactly 3 psi counts. If either side reaches 3 psi, test both values. Do not mask an entire cell, use a different component to gate a reading, or clamp the denominator.
- Percent change is 100 × |fine − coarse| / coarse for nonnegative component magnitudes. Zero to eligible is infinite and fails. At most 2% passes, including exactly 2%. One eligible failure in either pair fails the study. Use uncapped values for decisions. Preserve the packed failure flags and failed element IDs.
- Use python -m pytest -q and python solve.py for preflight. Launch production solves only when requested. This is a project criterion, not official NASA certification.
