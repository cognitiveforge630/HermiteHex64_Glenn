"""Time the two-sided stress kernel on a subset of verified D1/D2 fields."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from time import perf_counter
import os
import numpy as np
from threadpoolctl import threadpool_limits


def run(c, cells, options):
    import tensor_audit as t
    a,u = c.load(1)
    b,v = c.load(2)
    ids,p = c.parents(a,b)
    pattern = np.c_[a.h[p],b.h[ids],b.lo[ids]-a.lo[p]]
    _,group,counts = np.unique(pattern, axis=0, return_inverse=True, return_counts=True)
    rows = np.flatnonzero(group.ravel() == counts.argmax())
    rows = rows[np.linspace(0,len(rows)-1,min(len(rows),cells),dtype=int)]
    h,k,d = pattern[rows[0]].reshape(3,3)
    operators = []
    for m,w,indices,width,offset in ((a,u,p,h,d),(b,v,ids,k,np.zeros(3))):
        op = c.operator((offset+c.POINTS*k)/width,width,full=True)
        ref = c.checks.reference(c.POINTS,op,width,offset,k,c.D,True)
        operators.append((m,w,indices,width,offset,op,ref,t.factors(width,offset,k),
                          t.factors(width,offset,k,c.checks._line)))

    def batch(ix, fast=True):
        readings, refs, maxima = [], [], []
        for m,w,indices,width,offset,op,ref,plan,other in operators:
            i = indices[ix]
            stress = (t.reference(m,w,i,other) if fast else c.checks.reference_stress(m,w,i,ref))
            peaks = {}
            val = c.evaluate(m,w,i,plan if fast else op,peaks,stress,(width,offset,k))
            maxima.append([peaks[name] for name in sorted(peaks)])
            c.checks.verify_values(m,w,i,stress,val)
            readings.append(val)
            refs.append(stress)
        def resolve(x,y):
            return c.checks.resolve_thresholds(x,y,lambda:c.local(a,u,p[ix],centered=False),
                    lambda:c.local(b,v,ids[ix],centered=False),h,k,d,c.POINTS,c.D)
        resolve(*readings)
        mask,pct = c.screen(*readings)
        flags = c.verify_decisions(*refs,*readings,mask,pct,resolve)
        return flags, np.packbits((pct>2).transpose(0,2,1),axis=2),pct.max(1),np.array(maxima)[None]

    def combine(results):
        flags,failed,worst,peaks = (np.concatenate(data) for data in zip(*results))
        return flags,failed,worst,peaks.max(0)

    print(f"Sample only, {len(rows)} D2 cells per trial. Excludes setup and I/O.")
    batch(rows[:2])
    with threadpool_limits(6,user_api="blas"):
        start = perf_counter()
        baseline = combine(batch(rows[i:i+256],False) for i in range(0,len(rows),256))
        elapsed = perf_counter()-start
        print(f"Dense 6 BLAS threads: {len(rows)/elapsed:.0f} cells/s")
    rates = {}
    with threadpool_limits(1,user_api="blas"):
        for n in options:
            start = perf_counter()
            with ThreadPoolExecutor(n) as pool:
                test = combine(pool.map(batch,(rows[i:i+64] for i in range(0,len(rows),64))))
            secs = perf_counter()-start
            for i in (0,1):
                np.testing.assert_array_equal(test[i],baseline[i])
            np.testing.assert_allclose(test[2],baseline[2],rtol=1e-9,atol=1e-7)
            np.testing.assert_allclose(test[3],baseline[3],rtol=1e-9,atol=1e-7)
            rates[n] = len(rows)/secs
            print(f"Tensor {n} workers: {rates[n]:.0f} cells/s, {elapsed/secs:.2f}x, masks match")
    print("Fastest tested tensor worker count",max(rates,key=rates.get))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cells",type=int,default=4096)
    parser.add_argument("--workers",type=int,nargs="+",choices=range(1,23),default=[4,6,8,12,16,22])
    args = parser.parse_args()
    if args.cells < 1:
        parser.error("Positive cell count required")
    os.environ["HEX64_MESH"] = "refined"
    import compare
    run(compare,args.cells,args.workers)
