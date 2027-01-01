"""Double-precision sum factorization for the closed grid and extra supports."""
import numpy as np
from numba import njit
if __package__:
    from .hex64 import shapes, D
else:
    from hex64 import shapes, D


@njit(cache=True, nogil=True)
def inspect_stress(stress, reference, limits):
    """One pass over all six components. Defer borderline batches to the precise path."""
    maxima = np.zeros(5)
    values = np.empty((len(stress),1387,3))
    near = False
    for i in range(len(stress)):
        for j in range(1387):
            for q in range(6):
                a, b = stress[i,j,q], reference[i,j,q]
                if not np.isfinite(a) or not np.isfinite(b) or abs(a-b) > 1e-7+1e-9*abs(b):
                    raise ValueError("Invalid stress or reference mismatch")
            xx,yy,zz,xy,yz,xz = stress[i,j]
            radius = np.hypot((xx-yy)/2,xy)
            center = (xx+yy)/2
            peaks = (zz,-zz,np.hypot(yz,xz),radius-center,radius+center)
            for q in range(5):
                if not np.isfinite(peaks[q]):
                    raise ValueError("Nonfinite material magnitude")
                maxima[q] = max(maxima[q],peaks[q])
                if q < 4 and abs(peaks[q]-limits[q]) <= 1e-7+1e-9*limits[q]:
                    near = True
            values[i,j,0] = max(zz,0.)
            values[i,j,1] = max(-zz,0.)
            values[i,j,2] = abs(yz)
    return near, maxima, values


def factors(width, offset, size, line=None, *, nodes=None):
    result = []
    grids = (np.linspace(0, 1, 11), np.arange(4)/3) if nodes is None else (nodes,)
    for t in grids:
        axes = []
        for h, d, k in zip(width, offset, size):
            x = (d + k*t)/h
            if line is None:
                v, g = np.array([shapes(s,h) for s in x]).transpose(1,0,2)
            else:
                v, g = line(x,h)
            axes.append((v,g))
        result.append(axes)
    return result


EXTRA = np.flatnonzero(np.isin(np.indices((4,4,4)), [1,2]).any(0).ravel())


def primary(jets, plan):
    """Contract X, Y, Z in order, sharing the undifferentiated prefixes."""
    b = len(jets)
    a = jets.reshape(b,8,8*8*3)
    if len(plan) != 1:
        out = np.empty((b,1387,6))
    for (x,dx),(y,dy),(z,dz) in plan:
        n = len(x)
        def finish(matrix, field):
            return matrix @ field.reshape(b,n,n,8,3)
        vx = (x @ a).reshape(b,n,8,24)
        gx = finish(z,y @ (dx @ a).reshape(b,n,8,24))
        gy = finish(z,dy @ vx)
        gz = finish(dz,y @ vx)
        strain = np.stack((gx[...,0],gy[...,1],gz[...,2],
                           gy[...,0]+gx[...,1],gz[...,1]+gy[...,2],
                           gz[...,0]+gx[...,2]),axis=-1)
        stress = strain.reshape(b,-1,6) @ D.T
        if len(plan) == 1:
            return stress
        if n == 11:
            out[:,:1331] = stress
        else:
            out[:,1331:] = stress[:,EXTRA]
    return out


def reference(mesh, field, ids, plan):
    """Gather from VTK connectivity and contract Z, Y, X with the Lagrange basis."""
    origins = mesh.xyz[mesh.cells[ids,0]]
    i,j,k = [6*np.searchsorted(axis,x)[:,None] + np.arange(8)
             for axis,x in zip(mesh.axes,origins.T)]
    jets = field[i[:,:,None,None],j[:,None,:,None],k[:,None,None,:]]
    jets[:,::2,::2,::2] -= jets[:,-2,-2,-2].copy()[:,None,None,None,:]
    values = np.ascontiguousarray(jets.transpose(0,4,1,2,3))
    blocks = []
    for (x,dx),(y,dy),(z,dz) in plan:
        n = len(x)
        vz = values @ z.T
        def last(mx, data):
            grad = mx @ data.reshape(len(ids),3,8,n*n)
            return grad.reshape(len(ids),3,n**3).transpose(0,2,1)
        X = last(dx,y @ vz)
        Y = last(x,dy @ vz)
        Z = last(x,y @ (values @ dz.T))
        s = np.empty((len(ids), n**3, 6))
        s[:,:,:3] = np.stack((X[:,:,0],Y[:,:,1],Z[:,:,2]),-1) @ D[:3,:3].T
        s[:,:,3] = D[3,3]*(X[:,:,1]+Y[:,:,0])
        s[:,:,4] = D[4,4]*(Y[:,:,2]+Z[:,:,1])
        s[:,:,5] = D[5,5]*(Z[:,:,0]+X[:,:,2])
        if n == 4 and len(plan) != 1:
            interior = np.ones((4,4,4),bool)
            interior[::3,::3,::3] = False
            s = s[:,interior.ravel()]
        blocks.append(s)
    return np.concatenate(blocks,axis=1)
