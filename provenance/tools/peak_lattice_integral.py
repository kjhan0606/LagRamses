"""Initial compact dark matter contrasts with the same trilinear displacement map."""
from pathlib import Path
import ctypes as ct
import json
import numpy as np
from scipy.spatial import cKDTree
from lcdm_g434_trace_density import grid

lib=ct.CDLL('./integral.so')
kernel=lib.integrate_cells
arr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
kernel.argtypes=[ct.c_int,arr,ct.c_int,arr,arr,arr]
kernel.restype=None
radii=np.array([2,4,8,16])
vol=64*np.pi*radii[:,None]**3/315
centres=(np.indices((7,)*3).reshape(3,-1).T-3)*16


def integrate(x,order):
    assert x.shape==(len(x),)*3+(3,) and np.isfinite(x).all()
    if order:
        nodes,w=np.polynomial.legendre.leggauss(order)
        nodes,w=(nodes+1)/2,w/2
    else:
        nodes,w=np.array([0.]),np.array([1.])
    a=np.zeros((4,343))
    kernel(len(x),np.ascontiguousarray(x),len(w),nodes,w,a)
    return a/vol-1


def positions():
    meta=json.loads(Path('zoom/summary.json').read_text())
    assert meta['site']=='l_PP'
    target=np.array(meta['shifted_box'])*16384
    np.testing.assert_array_equal(target,[8224]*3)
    seed=Path('zoom/l/ics')
    box=256*float(np.fromfile(seed/'level_008/ic_deltab','<f4',count=1,offset=16)[0])
    box*=float(np.fromfile(seed/'level_008/ic_deltab','<f4',count=1,offset=44)[0])/100
    np.testing.assert_allclose(box,100.,rtol=1e-6)
    folder=seed/'level_014'
    mask,origin=grid(folder/'ic_refmap',99,14,box_mpc_h=100.)
    xyz=[]
    for k in 'xyz':
        a,o=grid(folder/('ic_posc'+k),99,14,box_mpc_h=100.)
        np.testing.assert_array_equal(o,origin)
        assert mask.shape==a.shape
        xyz.append(a.T)
    # Bound all interpolated displacements by the global max of the input.
    reach=max(float(np.max(abs(v))) for v in xyz)*16384/box
    h=int(np.ceil(64+reach+3))
    start=target.astype(int)-h-origin
    assert (start>=0).all() and (start+2*h<=mask.shape[::-1]).all()
    sl=tuple(slice(s,s+2*h) for s in start)
    assert (mask.T[sl]==1).all()
    delta=(np.stack([x[sl] for x in xyz],axis=-1).astype(float)/box).astype('f4').astype(float)*16384
    assert np.max(abs(delta))<=reach+1e-4
    for d in range(3):
        sh=[1,1,1]
        sh[d]=2*h
        delta[...,d]+=(np.arange(2*h)-h+.5).reshape(sh)
    return delta


def main():
    x=positions()
    particle=integrate(x,0)
    p=x.reshape(-1,3)
    tree=cKDTree(p)
    for i,r in enumerate(radii):
        check=[(np.maximum(0,1-(((p[ii]-c)/r)**2).sum(1))**3).sum() for c,ii in zip(centres,tree.query_ball_point(centres,r))]
        np.testing.assert_allclose(check/vol[i]-1,particle[i],atol=1e-10,rtol=0)
    del tree
    # Five-point Gauss integration is exact on cells wholly within the
    # sphere. Partial cells require an explicit quadrature check.
    lower=integrate(x,3)
    high=integrate(x,5)
    out={}
    for r,a,b,c in zip(radii,particle,lower,high):
        rms=lambda y:np.sqrt(np.mean(y*y))
        out[int(r)]=dict(reference_std=c.std(),particle_std=a.std(),bias=(a-c).mean(),
                difference_over_std=rms(a-c)/c.std(),quadrature_over_std=rms(b-c)/c.std(),
                correlation=np.corrcoef(a,c)[0,1])
    np.savetxt('contrast.tsv',np.column_stack([centres,particle.T,lower.T,high.T]),delimiter='\t',
               header='x y z '+' '.join(f'{t}_R{r}' for t in ('particle','gauss3','gauss5') for r in radii))
    return dict(side=len(x),summary=out)


print(json.dumps(main(),indent=2,allow_nan=False))
