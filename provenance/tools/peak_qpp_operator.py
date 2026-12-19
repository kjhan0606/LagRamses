"""Test the L8 velocity change predicted by the lagMUSIC Poisson operators."""
import json
from pathlib import Path
import numpy as np
from scipy.fft import rfftn, irfftn
from qumond_peak_zoom_registration import cube, FIELDS

sites = {s:json.loads(Path(s,"summary.json").read_text()) for s in ("q_PP","l_PP")}
reference = json.loads(Path("moments.json").read_text())
n=256
k=2*np.pi*np.fft.fftfreq(n)
wave=(k[:,None,None],k[None,:,None],np.abs(k[:n//2+1])[None,None,:])
k2=sum(t*t for t in wave)
laplace=sum((np.cos(2*t)-16*np.cos(t)+15)/6 for t in wave)
ratio=np.divide(k2,laplace,out=np.ones_like(k2),where=k2!=0)

def predict(v,axis):
    # Replace the Fourier gradient and inverse Laplacian by the two
    # fourth-order symbols in lagMUSIC fb3cd8c1, poisson_hybrid_kernel.hh.
    # The 1D gradient ratio is zero at Nyquist, one in the zero limit.
    t=wave[axis]
    g=(8*np.sin(t)-np.sin(2*t))/6
    grad=np.divide(g,t,out=np.ones_like(g),where=t!=0)
    grad[np.abs(t)==np.pi]=0
    spectrum=rfftn(v)
    result=irfftn(spectrum*ratio*grad,s=v.shape)
    assert np.isfinite(result).all()
    return result

off=np.indices((5,)*3).reshape(3,-1).T-2
off=off[(off**2).sum(1)<=4]
assert len(off)==33
norm=np.linalg.norm
out={}
for model in "ql":
    row=out[model]={}
    samples={s:{} for s in sites}
    for axis,field in enumerate(FIELDS[1:]):
        parent,h=cube(Path("parent",model,"ics/level_008",field))
        parent=parent.T.astype(float)
        assert parent.shape==(n,n,n)
        pred=predict(parent,axis)
        for site,meta in sites.items():
            actual,h1=cube(Path(site,model,"ics/level_008",field))
            assert h1==h
            actual=np.roll(actual.T.astype(float),-np.array(meta["shift_xyz"]),axis=(0,1,2))
            for target,reg in sites.items():
                at=tuple(((reg["original_xyz"]+off)%n).T)
                group=samples[target].setdefault(site,dict(parent=[],pred=[],actual=[]))
                for name,v in zip(group,(parent,pred,actual)):
                    group[name].append(v[at])
            item=row.setdefault(site,dict(field={},sites={}))
            item["field"][field]=dict(rms_change=norm(actual-parent)/norm(parent),
                rms_residual=norm(actual-pred)/norm(parent),
                residual_over_change=norm(actual-pred)/norm(actual-parent))
    rho,h=cube(Path("parent",model,"ics/level_008/ic_deltab"))
    x=off*(h[3]*h[7]*1000)
    for site in sites:
        for target,reg in sites.items():
            v={k:np.column_stack(a) for k,a in samples[target][site].items()}
            w=1+rho.T[tuple(((reg["original_xyz"]+off)%n).T)].astype(float)
            dx=x-np.average(x,axis=0,weights=w)
            j={k:np.average(np.cross(dx,a-np.average(a,axis=0,weights=w)),axis=0,weights=w)
               for k,a in v.items()}
            ref=reference[model][target]["centred" if site==target else "distant"]
            np.testing.assert_allclose(j["parent"],ref["parent"],atol=1e-13,rtol=1e-8)
            np.testing.assert_allclose(norm(j["actual"]),ref["velocity_swap_norm"],atol=1e-13,rtol=1e-8)
            row[site]["sites"][target]=dict(norms={k:norm(a) for k,a in j.items()},
                residual_over_vector_change=norm(j["actual"]-j["pred"])/norm(j["actual"]-j["parent"]),
                j={k:a.tolist() for k,a in j.items()})
print(json.dumps(out,indent=2,allow_nan=False))
