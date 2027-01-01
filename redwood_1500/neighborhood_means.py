"""Exploratory volume means on identical D1 boxes across saved Redwood fields.

A ring expands the D1 index box by one cell along each axis, including
diagonal neighbors. Beam boundaries truncate boxes. No study decision changes.
"""
import json
import os
from datetime import datetime
from pathlib import Path
import numpy as np

NAMES = ("abs_YZ", "abs_XZ", "resultant")
ORDERS = (6, 8)


def mean_bounds(c, y, x):
    """Bound mean norms by the norm of the mean and mean Bernstein control norms."""
    cy,cx = (c.integration.coefficients(s).reshape(len(s),-1) for s in (y,x))
    my,mx = cy.mean(1),cx.mean(1)
    lower = np.column_stack((abs(my),abs(mx),np.hypot(my,mx)))
    upper = np.column_stack((abs(cy).mean(1),abs(cx).mean(1),np.hypot(cy,cx).mean(1)))
    # Split cells with a possible sign change once along the most variable
    # axis. Bernstein subdivision preserves the polynomial on both halves.
    crossing = ((cy.min(1)<0) & (cy.max(1)>0)) | ((cx.min(1)<0) & (cx.max(1)>0))
    for i in np.flatnonzero(crossing):
        pair = np.stack((cy[i],cx[i])).reshape(2,8,8,8)
        axis = 1 + np.argmax([abs(np.diff(pair,axis=d)).max() for d in (1,2,3)])
        lines = np.moveaxis(pair,axis,-1)
        halves = np.stack([lines @ matrix.T for matrix in
                           (c.integration.HALF,c.integration.RIGHT)],axis=1).reshape(2,2,-1)
        y0,x0 = halves.mean(2)
        lower[i] = [abs(y0).mean(),abs(x0).mean(),np.hypot(y0,x0).mean()]
        upper[i] = [abs(halves[0]).mean(),abs(halves[1]).mean(),np.hypot(*halves).mean()]
    # Allow for floating-point conversion and volume aggregation.
    pad = 1e-7 + 1e-9*upper
    return np.maximum(lower-pad,0),upper+pad


def uncertain(a,b,floor,limit):
    """Intervals straddling eligibility or the allowed ratio need another check."""
    lo,hi = a
    left,right = b
    active = np.maximum(lo,left) >= floor
    possible = np.maximum(hi,right) >= floor
    low,high = 1-limit/100,1+limit/100
    inside = (lo>0) & (left>=low*hi) & (right<=high*lo)
    outside = (left>high*hi) | (right<low*lo)
    return possible & (~active | ~(inside | outside))


def integrate(c, base, level):
    print(f"Checking D{level} and integrating shear", flush=True)
    m, v = c.load(level)
    ids = np.flatnonzero(m.beam)
    if level == 1:
        parent = ids
    else:
        child, parent = c.parents(base, m, ratio=2**(level-1))
        c.require(np.array_equal(child, ids), "Child ordering")
    b = np.flatnonzero(base.beam)
    vol = m.h[ids].prod(1)
    weights = np.bincount(parent, vol, minlength=len(base.beam))[b]
    np.testing.assert_allclose(weights, base.h[b].prod(1), rtol=1e-12, atol=0)
    results = []
    bounds = np.full((2,len(m.beam),3),np.nan)
    for n in ORDERS:
        nodes, w = np.polynomial.legendre.leggauss(n)
        w = np.einsum("i,j,k->ijk", w,w,w).ravel()/8
        means = np.full((len(m.beam),3), np.nan)
        for h, group in m.groups:
            cells = group[m.beam[group]]
            if not len(cells):
                continue
            plan = c.tensor.factors(h, np.zeros(3), h, nodes=(nodes+1)/2)
            for start in range(0,len(cells),128):
                batch = cells[start:start+128]
                s = c.tensor.primary(c.local(m,v,batch),plan)
                y, x = s[...,4], s[...,5]
                if n == 8:
                    bounds[:,batch] = mean_bounds(c,y,x)
                means[batch] = np.column_stack((abs(y)@w, abs(x)@w, np.hypot(y,x)@w))
        c.require(np.isfinite(means[ids]).all(), "Incomplete stress integration")
        results.append(np.column_stack([
            np.bincount(parent, vol*values, minlength=len(base.beam))[b]/weights
            for values in means[ids].T]))
        print(f"D{level} order {n} complete", flush=True)
    c.require(np.isfinite(bounds[:,ids]).all(), "Incomplete mean bounds")
    for side in bounds:
        results.append(np.column_stack([
            np.bincount(parent,vol*values,minlength=len(base.beam))[b]/weights
            for values in side[ids].T]))
    return np.stack(results)


def boxes(base, data, ring):
    b = np.flatnonzero(base.beam)
    pos = np.column_stack(np.unravel_index(np.argsort(base.lookup.ravel())[b],
                                         base.lookup.shape))
    if not np.array_equal(base.lookup[tuple(pos.T)], b):
        raise ValueError("Invalid D1 indexing")
    volumes = base.h[b].prod(1)
    result = np.zeros_like(data)
    total = np.zeros(len(b))
    width = 2*ring+1
    for offset in np.ndindex((width,)*3):
        p = pos + np.array(offset)-ring
        rows = np.flatnonzero(((p >= 0) & (p < base.lookup.shape)).all(1))
        neighbors = base.lookup[tuple(p[rows].T)]
        rows = rows[base.beam[neighbors]]
        j = np.searchsorted(b, base.lookup[tuple(p[rows].T)])
        total[rows] += volumes[j]
        result[...,rows,:] += data[...,j,:]*volumes[j,None]
    return result/total[:,None], total


def summarize(c, base, data):
    b = np.flatnonzero(base.beam)
    c.require(data.shape == (3,4,len(b),3) and np.isfinite(data).all()
              and (data[:,2] <= data[:,3]).all(), "Missing neighborhood bounds")
    rows = []
    for ring in (0,1,2):
        means, volumes = boxes(base,data,ring)
        for i in (0,1):
            for q,name in enumerate(NAMES):
                a, z = means[i,:,:,q], means[i+1,:,:,q]
                unresolved = uncertain(a[2:],z[2:],c.FLOOR,c.LIMIT)
                # A stable bound can also disprove the displayed quadrature.
                bound_active,bound_pct = c.screen(a[2:].mean(0),z[2:].mean(0))
                a,z = a[:2],z[:2]
                active, pct = c.screen(a,z)
                unresolved |= (bound_active != active[1]) | ((bound_pct>c.LIMIT) != (pct[1]>c.LIMIT))
                raw = np.maximum(data[i,1,:,q],data[i+1,1,:,q]) >= c.FLOOR
                changed = (active[0] != active[1]) | ((pct[0]>c.LIMIT) != (pct[1]>c.LIMIT))
                n = int(active[1].sum())
                failures = int((pct[1]>c.LIMIT).sum())
                state = ("RECHECK" if changed.any() or unresolved.any() else "NO_DATA" if not n else
                         "EXCEEDS" if failures else "WITHIN")
                j = int(np.where(active[1],pct[1],-1).argmax())
                peak = float(pct[1,j])
                # Also retain the ring-zero comparison set as boxes expand.
                fixed = np.divide(100*abs(a[1]-z[1]),a[1],out=np.full_like(a[1],np.inf),
                                  where=a[1]>0)
                fixed[(a[1]==0) & (z[1]==0)] = 0
                fixed_peak = float(fixed[raw].max()) if raw.any() else None
                row = dict(fixed_ring0_count=int(raw.sum()),
                           fixed_ring0_max_pct=("unbounded" if fixed_peak==np.inf else fixed_peak),
                           rings=ring,pair=f"D{i+1}-D{i+2}",field=name,
                           centers=len(b),eligible=n,failed=failures,
                           dropped_vs_ring0=int((raw & ~active[1]).sum()),
                           gained_vs_ring0=int((~raw & active[1]).sum()),
                           order_disagreements=int(changed.sum()),
                           uncertain_centers=int(unresolved.sum()),
                           max_order_delta_psi=float(abs(means[i:i+2,0,:,q]-
                                                         means[i:i+2,1,:,q]).max()),
                           max_delta_all_psi=float(abs(a[1]-z[1]).max()),screen=state)
                if n:
                    row.update(max_pct=peak if np.isfinite(peak) else "unbounded",
                               d1_cell=int(b[j]),volume_in3=float(volumes[j]),
                               center_in=(base.lo[b[j]]+base.h[b[j]]/2).tolist(),
                               psi=[float(a[1,j]),float(z[1,j])])
                print(ring,row["pair"],name,state,"max%",row.get("max_pct","-"),
                      "failed/eligible",f"{failures}/{n}","dropped",row["dropped_vs_ring0"],
                      "fixed max%",row["fixed_ring0_max_pct"],"max psi diff",row["max_delta_all_psi"],
                      flush=True)
                rows.append(row)
    return rows


def main():
    from threadpoolctl import threadpool_limits
    if __package__:
        from . import compare as c, mesh, solve
    else:
        import compare as c, mesh, solve
    root = Path(os.environ["FEM_HEX64_OUTPUT_ROOT"])
    directory = root / "redwood_1500" / "yz_refined"
    c.require(mesh.REFINED and root.is_absolute() and directory.is_dir(),
              "Select the refined external results directory")
    c.RESULTS = mesh.RESULTS = solve.RESULTS = directory
    print("Reading",directory,flush=True)
    with c.checks.result_lock(directory), threadpool_limits(1,user_api="blas"):
        stamps = [c.pair_stamp(i) for i in (2,3)]
        base = mesh.read(1)
        identity = solve.fingerprint(base)
        data = np.stack([integrate(c,base,i) for i in (1,2,3)])
        rows = summarize(c,base,data)
        c.require(stamps == [c.pair_stamp(i) for i in (2,3)], "Fields changed")
        out = directory/"diagnostics"/datetime.now().strftime("means-%Y%m%d-%H%M%S-%f")
        out.mkdir(parents=True)
        np.savez(out/"means.npz",means=data[:,:2],bounds=data[:,2:],ids=np.flatnonzero(base.beam),
                 orders=ORDERS,fields=NAMES)
        report = dict(scope="Exploratory D1 neighborhood means only",stamps=stamps,
                      mesh_id=identity,archive_sha256=c.checks.file_hash(out/"means.npz"),
                      orders=ORDERS,floor_psi=c.FLOOR,limit_pct=c.LIMIT,rows=rows)
        (out/"summary.json").write_text(json.dumps(report,indent=2,allow_nan=False))
        print(out)


if __name__ == "__main__":
    main()
