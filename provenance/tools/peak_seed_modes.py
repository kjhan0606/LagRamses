"""Project measured L8 velocity Fourier modes through the exact L14 volume filters."""
import json
import sys
from pathlib import Path
import numpy as np
from scipy.fft import fftn
from qumond_peak_zoom_registration import cube

N=256
ratio=64
uniform=sys.argv[1:]==["uniform"]
assert uniform or not sys.argv[1:]
limit=112 if uniform else 48
m=np.arange(-limit,limit+1)
s=m[:,None,None]**2+m[None,:,None]**2+m[None,None,:]**2
cuts=(1,2,4,8,16,32,48)+((64,96,112) if uniform else ())
origin=np.array(json.loads(Path("target.json").read_text())["shifted_box"])*N-.5
np.testing.assert_array_equal(origin,[128]*3)
if uniform:
    meta=json.loads(Path("target.json").read_text())
    origin=origin-np.array(meta["shift_xyz"])
    np.testing.assert_array_equal(origin,meta["original_xyz"])
dx=json.loads(Path("lcdm.json").read_text())["checks"]["14"]["dx_pc"]
ref=np.load("reference.npz",allow_pickle=False)
centres=ref["centres"]
radii=ref["radii"]
points=np.arange(-3,4)*16
np.testing.assert_array_equal(centres,np.stack(np.meshgrid(points,points,points,indexing="ij"),axis=-1).reshape(-1,3))
phase=tuple(np.exp(2j*np.pi*np.outer(c+points/ratio,m)/N) for c in origin)
def transform(v,w):
    return np.einsum("ai,bj,ck,ijk->abc",*(w if isinstance(w,tuple) else (w,w,w)),v,optimize=True)

n=int(np.ceil(1458/dx))
x=np.arange(-n,n)+.5
d2=(x[:,None,None]**2+x[None,:,None]**2+x[None,None,:]**2)*dx**2
def weight(r):
    a=np.maximum(1-d2/r**2,0)**3
    return a/a.sum()

response=[]
for radius in radii:
    w=weight(radius)-weight(1458)
    h=transform(w,np.exp(2j*np.pi*np.outer(m,x)/(N*ratio)))
    assert abs(h.imag).max()<1.e-14 and abs(h[limit,limit,limit])<1.e-14
    # Single oblique mode, direct real-space evaluation at all test sites.
    mode=np.array([1,-2,3])
    ix=tuple(mode+limit)
    angle=2*np.pi*np.dot(centres/ratio+origin,mode)/N
    offset=2*np.pi*(x[:,None,None]-2*x[None,:,None]+3*x[None,None,:])/(N*ratio)
    expected=np.cos(angle)*np.sum(w*np.cos(offset))-np.sin(angle)*np.sum(w*np.sin(offset))
    probe=np.zeros_like(h)
    probe[ix]=probe[tuple(limit-mode)]=.5*h[ix]
    np.testing.assert_allclose(transform(probe,phase).real.ravel(),expected,atol=1.e-14,rtol=0)
    response.append(h.real)

norm=np.linalg.norm
out={}
arrays={}
for model in ("q","l"):
    v=ref[model+"_seed"]
    rec=np.zeros((len(cuts),)+v.shape)
    for j,axis in enumerate("xyz"):
        field,header=cube(Path(model)/f"ic8/ic_velb{axis}")
        assert field.shape==(N,)*3 and header[4:7]==(0.,0.,0.)
        np.testing.assert_allclose([header[7],header[8]],[.01,.0493017 if model=="q" else .315],rtol=1.e-6)
        ft=fftn(field.T.astype(float))*1000/N**3
        small=ft[np.ix_(m,m,m)]
        small[limit,limit,limit]=0
        del ft
        for i,h in enumerate(response):
            for b,c in enumerate(cuts):
                u=transform(small*h*(s<=c*c),phase)
                assert abs(u.imag).max()<1.e-10
                rec[b,:,i,j]=u.real.ravel()
    arrays[model]=rec
    table=out[model]={}
    for i,r in enumerate(radii):
        a=v[:,i]
        table[str(r)]={}
        for c,u in zip(cuts,rec[:,:,i,:],strict=True):
            table[str(r)][c]=dict(rms_m_s=norm(u)/np.sqrt(len(u)),ratio=norm(u)/norm(a),
                cosine=np.vdot(u,a)/norm(u)/norm(a),relative_residual=norm(u-a)/norm(a))
np.savez("projections.npz",centres=centres,radii=radii,cuts=cuts,**arrays)
print(json.dumps(out,indent=2,allow_nan=False))
