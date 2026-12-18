"""Volume-weighted compensated velocities in physical m/s at common comoving sites."""
from pathlib import Path
import json
import sys
import numpy as np
from peak_aperture import centres
from peak_zoom_curl import load_leaves
from qumond_peak_zoom_registration import cube

epoch=.01007596192292711
origin=np.array(json.loads(Path("target.json").read_text())["shifted_box"])*16384
np.testing.assert_array_equal(origin,[8224]*3)
dx=json.loads(Path("lcdm.json").read_text())["checks"]["14"]["dx_pc"]
radii=(365,729,1000)
n=int(np.ceil(1458/dx))
assert n+48<=66
idx=np.indices((2*n,)*3).reshape(3,-1).T-n
x=idx+.5
d2=np.sum(x*x,axis=1)*dx**2

def weight(radius):
    w=np.maximum(0,1-d2/radius**2)**3
    return w/w.sum()

weights=np.array([weight(r)-weight(1458) for r in radii])
np.testing.assert_allclose(weights.sum(1),0,atol=1e-14)
np.testing.assert_allclose(weights@x,0,atol=1e-13)
np.testing.assert_allclose(weights@(x*x),np.repeat([[(r*r-1458**2)/(11*dx**2)] for r in radii],3,axis=1),rtol=.005)

def crop(v,offset):
    start=(origin-offset).astype(int)
    assert np.all(start>=66) and np.all(start+66<=v.shape)
    return v[tuple(slice(i-66,i+66) for i in start)].astype(float)

def sample(v):
    assert v.shape==(3,132,132,132) and np.isfinite(v).all()
    out=[]
    for centre in centres:
        u=v[(slice(None),)+tuple((idx+centre+66).T)]
        out.append(weights@(u-u.mean(1,keepdims=True)).T)
    return np.array(out)

def rounding_bound(v):
    # Each stored float32 component can be displaced by up to half
    # the larger adjacent spacing under round-to-nearest.
    err=500*np.spacing(np.abs(v.astype(np.float32))).astype(float)
    return np.array([np.abs(weights)@err[(slice(None),)+tuple((idx+p+66).T)].T for p in centres])

def seed(key):
    arr=[]
    for axis in "xyz":
        field,h=cube(Path(key)/f"ic14/ic_velb{axis}")
        offset=np.array(h[4:7])/h[3]
        np.testing.assert_allclose(offset,np.rint(offset),atol=.002,rtol=0)
        np.testing.assert_allclose([h[7],h[8],h[10],h[11]],[.01,.315 if key=="l" else .0493017,67.36,.0493017],rtol=1e-6)
        arr.append(crop(field.T,np.rint(offset))*1000)
    return sample(np.array(arr)),h[7],rounding_bound(np.array(arr)/1000)

def snapshot(key):
    path=Path(key)/"output_00001"
    info=dict(line.strip().split("=",1) for line in (path/"info_00001.txt").read_text().splitlines() if "=" in line)
    meta={k.strip():v.strip() for k,v in info.items()}
    np.testing.assert_allclose(float(meta["aexp"]),epoch,rtol=1e-10,atol=0)
    unit=float(meta["unit_l"])/float(meta["unit_t"])/100
    f,mask,offset,_=load_leaves(key,path/"data_00001.h5","velocity")
    assert crop(mask,offset).all()
    return sample(np.array([crop(v,offset) for v in f])*unit)

norm=np.linalg.norm
def compare(a,b):
    return dict(rms_a=norm(a)/np.sqrt(len(a)),rms_b=norm(b)/np.sqrt(len(b)),
                ratio=norm(a)/norm(b),cosine=np.vdot(a,b)/norm(a)/norm(b),change=norm(a-b)/norm(b))

out={r:{} for r in radii}
vectors={}
if sys.argv[1:]==["precision"]:
    with np.load("reference.npz",allow_pickle=False) as ref:
        for model in ("q","l"):
            u,_,bound=seed(model)
            np.testing.assert_array_equal(u,ref[model+"_seed"])
            for i,r in enumerate(radii):
                out[r][model]=dict(max_relative_norm_error=norm(bound[:,i])/norm(u[:,i]),
                                   rms_bound_m_s=norm(bound[:,i])/np.sqrt(len(u)))
    print(json.dumps(out,indent=2,allow_nan=False))
    sys.exit(0)
assert not sys.argv[1:]
for model in ("q","l"):
    u,a,_=seed(model)
    v=snapshot(model)
    vectors[model+"_seed"]=u
    vectors[model+"_snapshot"]=v
    for i,r in enumerate(radii):
        out[r][model]=compare(v[:,i],u[:,i])
        out[r][model+"_a_velocity"]=compare(epoch*v[:,i],a*u[:,i])
for stage in ("seed","snapshot"):
    for i,r in enumerate(radii):
        out[r][stage]=compare(vectors["q_"+stage][:,i],vectors["l_"+stage][:,i])
np.savez("vectors.npz",centres=centres,radii=radii,**vectors)
print(json.dumps(dict(epoch=epoch,dx_pc=dx,sites=len(centres),results=out),indent=2,allow_nan=False))
