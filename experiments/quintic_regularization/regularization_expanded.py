"""Read-only Redwood pair diagnostic. Never updates the study or solves."""
import argparse
import csv
import gzip
import json
import os
from pathlib import Path
from tempfile import mkdtemp
from time import perf_counter
import numpy as np

NAMES = ('tension_zz','compression_zz','shear_yz','shear_xz','resultant','tension_xx','compression_xx','tension_yy','compression_yy','shear_xy','von_mises','compression_transverse','tension_transverse','signed_yz','signed_xz','signed_xy')
SCALES = (0,17)
FLOORS = (0,)


def quantities(s):
    xx,yy,z,xy,y,x = np.moveaxis(s,-1,0)
    vm = np.sqrt(((xx-yy)**2+(yy-z)**2+(z-xx)**2)/2+3*(xy**2+y**2+x**2))
    r = np.hypot((xx-yy)/2,xy)
    center = (xx+yy)/2
    return (np.maximum(z,0),np.maximum(-z,0),abs(y),abs(x),np.hypot(y,x),
            np.maximum(xx,0),np.maximum(-xx,0),np.maximum(yy,0),np.maximum(-yy,0),abs(xy),vm,
            np.maximum(r-center,0),np.maximum(r+center,0),y,x,xy)


def update(rows, a, b, ids, mesh, points, floor):
    if (a.shape != b.shape or a.shape != (len(ids),len(points))
            or not np.isfinite(a).all() or not np.isfinite(b).all()
           ):
        raise ValueError('Missing or invalid magnitudes')
    keep = np.maximum(abs(a),abs(b))>=floor
    delta = abs(b-a)
    raw = np.divide(100*delta,abs(a),out=np.full(a.shape,np.inf),where=a!=0)
    raw[a==b] = 0
    def witness(values,mask):
        i,j = np.unravel_index(np.where(mask,values,-1.).argmax(),a.shape)
        cell = int(ids[i])
        return dict(cell=cell,sample=int(j),xyz_in=(mesh.lo[cell]+mesh.h[cell]*points[j]).tolist(),
                    coarse_psi=float(a[i,j]),fine_psi=float(b[i,j]),delta_psi=float(delta[i,j]))
    count = int(keep.sum())
    bad = keep & (raw>2)
    failures = int(bad.sum())
    if failures:
        d = float(delta[bad].max())
        if d*50 > (rows.get('required_scale_psi') or 0):
            rows.update(required_scale_psi=d*50,controlling_point=witness(delta,bad))
    rows.setdefault('required_scale_psi',0. if count else None)
    if count and rows['required_scale_psi'] is None:
        rows['required_scale_psi']=0.
    rows['eligible'] = rows.get('eligible',0)+count
    rows['samples'] = rows.get('samples',0)+a.size
    if count:
        rows['max_delta_psi']=max(rows.get('max_delta_psi',0),float(delta[keep].max()))
    flags=[keep]
    for scale in SCALES:
        pct = raw if not scale else 100*delta/np.maximum(abs(a),scale)
        fail = keep & (pct>2)
        flags.append(fail)
        n = int(fail.sum())
        row = rows.setdefault('scales',{}).setdefault(str(scale),dict(failed=0,converted=0,peak_pct=None))
        row['failed']+=n
        if n:
            z = mesh.lo[ids,2,None]+mesh.h[ids,2,None]*points[None,:,2]
            row['last_failed_z_in'] = max(row.get('last_failed_z_in',0.),float(z[fail].max()))

        row['converted']+=failures-n
        row['status']='FAIL' if row['failed'] else 'WITHIN' if rows['eligible'] else 'BELOW_FLOOR'
        if count:
            peak = float(np.max(pct,where=keep,initial=0.))
            old = row['peak_pct']
            if old is None or (old!='infinite' and peak>old):
                row.update(peak_pct=peak if np.isfinite(peak) else 'infinite',worst=witness(pct,keep))
    return np.packbits(np.stack(flags,axis=1),axis=-1)


def scan(c,states,gauss,workers,path):
    fine=states[-1][0]
    coverage=c.coverage_checks
    points=coverage.GAUSS if gauss else c.POINTS
    expected=512 if gauss else 1387
    c.require(points.shape==(expected,3) and len(np.unique(points,axis=0))==expected,'Bad grid')
    coarse=states[0][0]
    fine_ids, parent_ids=c.parents(coarse,fine)
    c.require(np.array_equal(fine_ids,np.flatnonzero(fine.beam)),'Invalid fine IDs')
    c.require(np.array_equal(np.unique(parent_ids),np.flatnonzero(coarse.beam)),'Incomplete parent IDs')
    c.verify_coverage(coarse,np.unique(parent_ids),np.ones(int(coarse.beam.sum()),dtype=int))
    seen=np.zeros(len(fine.cells),np.int64)
    rows={str(f):{key:{} for key in NAMES} for f in FLOORS}
    total=int(fine.beam.sum())
    start=perf_counter()
    done=0
    with gzip.open(path,'wb',compresslevel=1) as stream:
        for cells,widths,stress in coverage.blocks(c,states,coverage.NODES if gauss else None,workers=workers):
            ids=cells[-1]
            np.add.at(seen,ids,1)
            packed=[]
            for name,a,b in zip(NAMES,quantities(stress[0]),quantities(stress[1]),strict=True):
                # Store each eligibility mask followed by each scale's failure mask.
                for f in FLOORS:
                    packed.append(update(rows[str(f)][name],a,b,ids,fine,points,f))
            stream.write(np.column_stack([ids.astype('<i8').view('u1').reshape(-1,8)]+
                         [x.reshape(len(ids),-1) for x in packed]).tobytes())
            done+=len(ids)
            if done%4096<len(ids) or done==total:
                print(path.name,done,'/',total,'ETA min',round((total-done)*(perf_counter()-start)/done/60,1),flush=True)
    c.require(np.array_equal(seen,fine.beam.astype(int)),'Incomplete beam coverage')
    c.verify_coverage(fine,np.flatnonzero(fine.beam),seen[fine.beam])
    for f,fields in rows.items():
        for name,item in fields.items():
            c.require(item['samples']==total*expected,'Sample count mismatch')
            print(f,name,'raw %, eps17 %, required psi',item['scales']['0']['peak_pct'],
                  item['scales'].get('17',{}).get('peak_pct','-'),item['required_scale_psi'])
    return dict(floors=rows,flags=path.name,sha256=c.checks.file_hash(path),
                cells=total,points_per_cell=expected,record_bytes=8+len(NAMES)*len(FLOORS)*(1+len(SCALES))*((expected+7)//8))


def write_table(results, path):
    """One row per grid, pair, component, floor and denominator scale."""
    fields=('pair','grid','qoi','floor_psi','scale_psi','samples','eligible',
            'failed','converted','peak_pct','max_delta_psi','required_scale_psi','status','last_failed_z_in')
    with path.open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=fields)
        writer.writeheader()
        for pair,grids in results['pairs'].items():
            for grid,g in grids.items():
                for floor,components in g['floors'].items():
                    for qoi,r in components.items():
                        for scale,x in r['scales'].items():
                            writer.writerow(dict(pair=pair,grid=grid,qoi=qoi,
                                floor_psi=floor,scale_psi=scale,samples=r['samples'],
                                eligible=r['eligible'],failed=x['failed'],converted=x['converted'],
                                peak_pct=x['peak_pct'],max_delta_psi=r.get('max_delta_psi'),
                                required_scale_psi=r['required_scale_psi'],status=x['status'],last_failed_z_in=x.get('last_failed_z_in')))


def report_minimum(results):
    for floor in FLOORS:
        f=str(floor)
        values=[field['required_scale_psi'] for pair in results['pairs'].values()
                for grid in pair.values() for field in grid['floors'][f].values()]
        eligible_values=[v for v in values if v is not None]
        value=max(eligible_values,default=None)
        results['minimum_scale_floor_'+f]=value
        results['below_floor_rows_'+f]=sum(v is None for v in values)
        print('Selected pairs, floor',f,'minimum denominator scale for eligible rows (psi)',value,
              'below-floor rows',results['below_floor_rows_'+f],flush=True)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers',type=int,default=6,choices=range(1,23))
    parser.add_argument('--pair',type=int,choices=(2,3))
    parser.add_argument('--epsilon',type=float,default=17.)
    args=parser.parse_args()
    global SCALES
    if not np.isfinite(args.epsilon) or args.epsilon<=0: parser.error("epsilon must be positive and finite")
    SCALES=(0,int(args.epsilon) if args.epsilon.is_integer() else args.epsilon)
    os.environ.update(HEX64_MESH='refined',HEX64_NESTED='1')
    if not os.environ.get('FEM_HEX64_OUTPUT_ROOT') or not os.environ.get('FEM_MICROMESH_ROOT'):
        parser.error('Set FEM_HEX64_OUTPUT_ROOT and FEM_MICROMESH_ROOT to existing absolute directories')
    import compare as c
    import audit_round6 as audit
    import mesh,solve
    root=audit.select_results(c,mesh,solve)
    levels=[args.pair] if args.pair else [2,3]
    needed=sorted({j for i in levels for j in (i-1,i)})
    for i in needed:
        for path in (root/f'D{i}.npz',mesh.ROOT/f'micromesh_density{i}_yz_refined_bc.vtk'):
            if not path.is_file():
                raise FileNotFoundError(path)
    print('Checkpoint root:',root,'Mesh root:',mesh.ROOT,flush=True)
    with c.checks.result_lock(root):
        stamps={i:c.pair_stamp(i) for i in levels}
        save=root/'diagnostics'
        save.mkdir(exist_ok=True)
        out=Path(mkdtemp(prefix='regularization-expanded-',dir=save))
        print(out,flush=True)
        results=dict(scope='Pairwise float64 diagnostic only',limit_pct=2,scales=SCALES,floors=FLOORS,components=NAMES,
                     script_sha256=c.checks.file_hash(Path(__file__)),stamps=stamps,pairs={})
        left=None
        for level in levels:
            pair=f'D{level-1}_D{level}'
            if left is None:
                left=c.load(level-1)
                audit.constraints(*left,level-1)
            right=c.load(level)
            audit.constraints(*right,level)
            for i,state in enumerate((left,right),level-1):
                c.require(state[0].beam.sum()==(14400,98304,786432)[i-1],'Unexpected mesh')
            rows=results['pairs'][pair]={}
            for grid in ('scheduled','gauss'):
                rows[grid]=scan(c,(left,right),grid=='gauss',args.workers,out/f'{pair}-{grid}.gz')
            left=right
            c.require(stamps=={i:c.pair_stamp(i) for i in levels},'Changed inputs')
            (out/(pair+'.json')).write_text(json.dumps(results,indent=2,allow_nan=False))
        report_minimum(results)
        write_table(results,out/'summary.csv')
        (out/'summary.json').write_text(json.dumps(results,indent=2,allow_nan=False))
        print(out/'summary.json')
        return out/'summary.json'


if __name__=='__main__':
    main()