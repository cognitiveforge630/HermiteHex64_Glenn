"""Independent extra interior and common-location checks for Redwood."""
from gzip import GzipFile
from itertools import product
import numpy as np

if __package__:
    from .integration import NODES
else:
    from integration import NODES


GAUSS = np.array(list(product(NODES, repeat=3)))
NEIGHBORS = np.array(list(product((-1,0,1), repeat=3)))


def blocks(c, states, nodes=None):
    """Map whole fine cells, keeping both element sides at coincident points."""
    fine = states[-1][0]
    ids = np.flatnonzero(fine.beam)
    mapped = []
    geometry = []
    for i, (mesh, _) in enumerate(states):
        if mesh is fine:
            cells = ids
        else:
            fine_ids, cells = c.parents(mesh, fine, ratio=2**(len(states)-1-i))
            c.require(np.array_equal(fine_ids, ids), "Fine cell order mismatch")
        offset = fine.lo[ids] - mesh.lo[cells]
        c.require((offset >= 0).all() and (offset+fine.h[ids] <= mesh.h[cells]).all(),
                  "Fine cell crosses parent")
        geometry.extend((mesh.h[cells], offset))
        mapped.append(cells)
    groups, inverse = np.unique(np.column_stack(geometry), axis=0, return_inverse=True)
    seen = np.zeros(len(ids), np.uint8)
    for g, row in enumerate(groups):
        widths = row.reshape(-1,2,3)
        size = widths[-1,0]
        plans = [(c.tensor.factors(h,d,size,nodes=nodes),
                  c.tensor.factors(h,d,size,c.checks._line,nodes=nodes)) for h,d in widths]
        selection = np.flatnonzero(inverse.ravel() == g)
        for start in range(0,len(selection),32):
            ix = selection[start:start+32]
            seen[ix] += 1
            cells = [v[ix] for v in mapped]
            stress = []
            for (mesh,field), batch, (plan,ref) in zip(states,cells,plans):
                a = c.tensor.primary(c.local(mesh,field,batch), plan)
                b = c.tensor.reference(mesh,field,batch,ref)
                c.require(a.shape == b.shape == (len(ix),1387 if nodes is None else len(nodes)**3,6)
                          and np.isfinite(a).all() and np.allclose(a,b,atol=1e-7,rtol=1e-9),
                          "Missing or inconsistent mapped stress")
                stress.append(a)
            yield cells, widths, stress
    c.require(len(ids) and (seen == 1).all(), "Missing or repeated fine cell")


def changes(c, states, cells, widths, stress, points, *, scheduled):
    """Use the union of eligible locations for every adjacent comparison."""
    q = np.stack([c.components(s[..., [2,4]]) for s in stress])
    peak = q.max(0)
    eligible = peak >= c.FLOOR
    guard = 1e-7 + 1e-9*peak
    near = abs(peak-c.FLOOR) <= guard
    ratios = []
    for a,b in zip(q,q[1:]):
        delta = abs(b-a)
        pct = np.zeros_like(a)
        pct[eligible & (a == 0) & (b != 0)] = np.inf
        np.divide(100*delta,a,out=pct,where=eligible & (a > 0))
        ratios.append(pct)
        near |= eligible & (abs(delta-.02*a) <= 3*guard)
    # Recheck both comparisons from original jets at a borderline point.
    # Zero to zero means no change even when a third level activates the point.
    for i,j in zip(*np.nonzero(near.any(2))):
        exact = []
        for (mesh,field), batch, (h,d) in zip(states,cells,widths):
            jets = c.local(mesh,field,batch[i:i+1],centered=False).reshape(8,8,8,3)
            s = c.checks.precise_stress(jets,h,d,widths[-1,0],points[j],c.D,None,
                                        rational=True, scheduled=scheduled)
            exact.append((max(s[2],0),max(-s[2],0),abs(s[4])))
        for k in np.flatnonzero(near[i,j]):
            values = [s[k] for s in exact]
            keep = max(values) >= c.FLOOR
            eligible[i,j,k] = keep
            for pct,a,b in zip(ratios,values,values[1:]):
                ratio = 0 if not keep or a == b else (100*abs(b-a)/a if a else np.inf)
                pct[i,j,k] = (np.nextafter(2.,np.inf) if ratio > 2 and float(ratio) == 2
                              else float(ratio))
    return eligible, ratios


def common(c, states, folder, *, replay=False):
    """Stream each D3 ID and its eligibility, D1-D2 and D2-D3 failure bits."""
    path = folder / "common_d3.gz"
    eligible = np.zeros(3,np.int64)
    failed = np.zeros((2,3),np.int64)
    worst = np.full((2,3),-1.)
    locations = [[None]*3 for _ in range(2)]
    with GzipFile(path, "rb" if replay else "wb", compresslevel=1) as stream:
        for cells, widths, stress in blocks(c,states):
            mask, ratios = changes(c,states,cells,widths,stress,c.POINTS,scheduled=True)
            eligible += mask.sum((0,1))
            bits = [mask]
            for i,pct in enumerate(ratios):
                bad = pct > c.LIMIT
                bits.append(bad)
                failed[i] += bad.sum((0,1))
                for k in range(3):
                    values = np.where(mask[...,k],pct[...,k],-1.)
                    row,j = np.unravel_index(values.argmax(),values.shape)
                    if values[row,j] > worst[i,k]:
                        worst[i,k] = values[row,j]
                        locations[i][k] = [int(cells[-1][row]), int(j)]
            packed = np.packbits(np.stack(bits,axis=1).transpose(0,1,3,2),axis=-1)
            records = np.column_stack((cells[-1].astype("<i8").view(np.uint8).reshape(-1,8),
                                       packed.reshape(len(mask),-1))).tobytes()
            if replay:
                c.require(stream.read(len(records)) == records, "Common D3 evidence mismatch")
            else:
                stream.write(records)
        if replay:
            c.require(not stream.read(1), "Extra common D3 evidence")
    status = "FAIL" if failed.any() else ("PASS" if eligible.all() else "INSUFFICIENT_DATA")
    return dict(status=status,components=list(c.FIELDS),eligible=eligible.tolist(),
                failed=failed.tolist(),element_sample=locations,
                max_pct=[[None if x < 0 else float(x) if np.isfinite(x) else "infinite"
                          for x in values] for values in worst],sha256=c.checks.file_hash(path))


def material(c, state, ids, geometry, size, stress, points):
    """Repeat near-limit interior readings using the actual off-grid abscissa."""
    magnitudes = c.material_values(stress)
    near = np.zeros(stress.shape[:2],bool)
    for name, limit in c.REFERENCES.items():
        near |= abs(magnitudes[name]-limit) <= 1e-7 + 1e-9*limit
    if near.any():
        mesh,field = state
        width,offset = geometry
        stress = stress.copy()
        for i in np.flatnonzero(near.any(1)):
            jets = c.local(mesh,field,ids[i:i+1],centered=False).reshape(8,8,8,3)
            for j in np.flatnonzero(near[i]):
                stress[i,j] = c.checks.precise_stress(jets,width,offset,size,points[j],
                                                       c.D,None,scheduled=False)
        magnitudes = c.material_values(stress)
    return magnitudes


def interior(c, left, right):
    """Check 8³ Gauss points and refine around the strongest observed peaks."""
    states = (left,right)
    leaders = {}
    def inspect(cells, widths, stress, points):
        _, (pct,) = changes(c,states,cells,widths,stress,points,scheduled=False)
        values = {"change_pct":pct.max(2)}
        for state,ids,geometry,s in zip(states,cells,widths,stress):
            metrics = material(c,state,ids,geometry,widths[-1,0],s,points)
            for key, a in metrics.items():
                if key in c.REFERENCES:
                    values[key] = np.maximum(values.get(key,0.),a)
        for key, a in values.items():
            i,j = np.unravel_index(a.argmax(),a.shape)
            if key not in leaders or a[i,j] > leaders[key][0]:
                leaders[key] = (float(a[i,j]),[v[i:i+1] for v in cells],widths,points[j])
    for cells,widths,stress in blocks(c,states,NODES):
        inspect(cells,widths,stress,GAUSS)
    # Halve the search radius at each step and stay on the same element side.
    for step in range(7):
        for peak,cells,widths,point in list(leaders.values()):
            if peak == 0 or not np.isfinite(peak):
                continue
            points = np.clip(point + NEIGHBORS*(.05/2**step),0.,1.)
            stress = []
            for (mesh,field), batch, (h,d) in zip(states,cells,widths):
                op = c.operator((d + points*widths[-1,0])/h,h,full=True)
                s = (c.local(mesh,field,batch) @ op).reshape(1,-1,6)
                c.require(np.isfinite(s).all(), "Nonfinite interior stress")
                stress.append(s)
            inspect(cells,widths,stress,points)
    result = {}
    for key,(peak,cells,_,point) in leaders.items():
        limit = c.LIMIT if key == "change_pct" else c.REFERENCES[key]
        result[key] = dict(maximum=peak if np.isfinite(peak) else "infinite",
                           element=int(cells[-1][0]),local=point.tolist(),failed=peak > limit)
    return dict(peaks=result, passed=not any(x["failed"] for x in result.values()))
