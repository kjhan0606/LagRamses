"""Compare strong and weak coherent baryonic fields at matched gas monopoles."""
import json
from pathlib import Path
import runpy
import numpy as np
from scipy.fft import rfftn,irfftn
from scipy.spatial import cKDTree
from scipy.stats import ncx2

s=runpy.run_path(str(Path(__file__).with_name('peak_gauss_total.py')))
n,unit,rhs,gn,centre=(s[k] for k in ('n','unit','rhs','gn','centre'))
with np.load('metrics.npz',allow_pickle=False) as f:
    xyz=f['l_xyz']
    t=f['l_tsc']
assert xyz.shape==(13610,3)
np.testing.assert_array_equal(xyz[11234],centre)
ix=tuple(xyz.T)
# Recover the physical Newtonian gas monopole at two radii using a
# periodic convolution independent of the earlier radial binning.
x=np.minimum(np.arange(n),n-np.arange(n)).astype(float)
d2=x[:,None,None]**2+x[None,:,None]**2+x[None,None,:]**2
modes=rfftn(rhs)
ref=np.loadtxt('total.tsv')
def gas(radius):
    ker=np.zeros_like(rhs)
    mask=d2<=24**2
    ker[mask]=ncx2.cdf((radius/1.5)**2,3,d2[mask]/1.5**2)
    result=irfftn(modes*rfftn(ker))[ix]*unit/(4*np.pi*n*radius**2)
    baseline=ref[(ref[:,0]==1.5)&(ref[:,1]==radius),2].item()
    np.testing.assert_allclose(result[11234],baseline,rtol=1e-10,atol=1e-24)
    return result
g=np.column_stack([gas(2),gas(4)])
common=np.all(t[:,:,3]==1,axis=1)
assert common.sum()==13247
valid=common&(g>0).all(axis=1)
coords=np.log10(g[valid])
octants=(xyz[valid]>=n//2)@np.array([4,2,1])
metrics=t[valid]
k=2*np.pi*np.fft.fftfreq(n)
k2=k[:,None,None]**2+k[None,:,None]**2+k[None,None,:n//2+1]**2
saved=dict(xyz=xyz[valid],gas=g[valid],tsc=metrics,original=np.flatnonzero(valid))
def compare(pairs):
    if not len(pairs):
        return dict(n=0)
    a,b=pairs.T
    val=metrics[a]-metrics[b]
    return dict(n=len(pairs),median_field_ratio=float(np.median(env[a]/env[b])),
                median_dloggas=np.median(coords[a]-coords[b],axis=0).tolist(),
                max_abs_dloggas=float(np.max(abs(coords[a]-coords[b]))),
                high=np.median(metrics[a,:,:3],axis=0).tolist(),
                low=np.median(metrics[b,:,:3],axis=0).tolist(),
                paired=np.median(val[:,:,:3],axis=0).tolist(),
                fraction_larger=np.mean(val[:,:,1]>0,axis=0).tolist())
report=dict(n_valid=int(sum(valid)),n_common=int(sum(common)))
for width in (8,12):
    kernel=np.exp(-.5*width**2*k2)
    env=unit*np.linalg.norm([irfftn(rfftn(v)*kernel)[ix][valid] for v in gn],axis=0)
    assert np.isfinite(env).all() and env.min()>0
    low,high=np.quantile(env,[1/3,2/3])
    saved[f'env{width}']=env
    result={}
    for tol in (.01,.025):
        pairs=[]
        for j in range(8):
            a=np.flatnonzero((octants==j)&(env>=high))
            b=np.flatnonzero((octants==j)&(env<=low))
            near=cKDTree(coords[a]).sparse_distance_matrix(cKDTree(coords[b]),tol,p=np.inf,output_type='ndarray')
            used=set()
            for i,h,d in np.sort(near,order=['v','i','j']):
                if a[i] not in used and b[h] not in used:
                    pairs.append((a[i],b[h]))
                    used.update((a[i],b[h]))
        pairs=np.asarray(pairs)
        assert np.unique(pairs).size==pairs.size
        a,b=pairs.T
        assert (octants[a]==octants[b]).all() and np.max(abs(coords[a]-coords[b]))<=tol
        saved[f'pairs{width}_{tol}']=pairs
        result[str(tol)]=dict(all=compare(pairs),octants=[compare(pairs[octants[a]==j]) for j in range(8)])
    report[str(width)]=result
np.savez_compressed('pairs.npz',**saved)
Path('environment.json').write_text(json.dumps(report,allow_nan=False,indent=2)+'\n')
