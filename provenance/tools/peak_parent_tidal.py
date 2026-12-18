"""Periodic gas-only force and its spatial variation at six fixed sites."""
import csv
import json
from pathlib import Path

import numpy as np
from scipy.fft import irfftn, rfftn
import sys

N = 256
branch = sys.argv[1] if len(sys.argv)>1 else "initial"
if branch == "initial":
    from qumond_peak_zoom_registration import cube
    data,h = cube(Path("ic_deltab"))
    a,om,h0,box,mass = .01,h[8],h[10],N*h[3],1.
    np.testing.assert_allclose(h[7:], [a,.0493017,.9506983,67.36,.0493017], rtol=2e-6)
    np.testing.assert_allclose(h[3:7], [100/.6736/N,0,0,0], rtol=2e-6)
else:
    from g434_matched_density import snapshot_density
    assert branch in ("q","n")
    report = json.loads(Path("epoch.json").read_text())
    delta,meta = snapshot_density(Path("data.h5"))
    assert meta==report["saved"] and report["steps"]==(1242 if sys.argv[2:]==["qfine"] else 621)
    assert not report["stars"] and not report["sinks"]
    np.testing.assert_allclose(delta[tuple(np.array(report["sites_xyz"]).T)],report["final"]["contrast"],atol=1e-14)
    data = delta.T
    a,om,h0,mass = (meta[k] for k in ("aexp","omega_m","h0","gas_mass_code"))
    box = meta["boxlen_ini"]/(h0/100)
    np.testing.assert_allclose([a,om,h0,box],[.02000715729523397,.0493017,67.36,100/.6736],rtol=2e-6)
# Match the cuRamses unit conversion in the pilot executable.
mpc = 3.08e24
time = a**2 * mpc / (h0*1e5)
length = a * box * mpc
a0 = 1.2e-8 * time**2 / length
assert data.shape == (N,)*3 and np.isfinite(data).all() and data.min() > -1
k = -4*N**2*np.sin(np.pi*np.arange(N)/N)**2
lap = k[:,None,None] + k[None,:,None] + k[None,None,:N//2+1]
lap[0,0,0] = 1

def solve(source):
    modes = rfftn(source)/lap
    modes[0,0,0] = 0
    p = irfftn(modes)
    check = sum(np.roll(p,1,i)+np.roll(p,-1,i)-2*p for i in range(3))*N**2
    err = np.linalg.norm(check-source)/np.linalg.norm(source)
    assert err < 1e-9
    g = np.array([(np.roll(p,1,i)-np.roll(p,-1,i))*(N/2) for i in range(3)])
    return p,g,err

rhs = 1.5*om*a*mass*(data.astype(float)-data.mean(dtype=float))
pn,gn,en = solve(rhs)
extra = np.zeros_like(rhs)
for i in range(3):
    normal = (np.roll(pn,-1,i)-pn)*N
    mag = np.sqrt(normal**2 + sum((.5*(v+np.roll(v,-1,i)))**2 for j,v in enumerate(gn) if j!=i))
    ratio = np.divide(a0,mag,out=np.zeros_like(mag),where=mag>0)
    flux = normal*2*ratio/(1+np.sqrt(1+4*ratio))
    extra += (flux-np.roll(flux,1,i))*N
assert abs(extra.sum()) < 1e-12*np.abs(extra).sum()
_,gq,eq = solve(rhs+extra)

def rms(g):
    return np.sqrt(np.sum(g*g,axis=0).mean())

result = dict(newton=rms(gn),qumond=rms(gq),ratio=rms(gq)/rms(gn),residuals=[en,eq],a0_code=a0)
if branch != "initial":
    key = "qumond" if branch=="q" else "newton"
    result.update(source=branch,aexp=a,logged=report["final_rms_force"],
                  relative_error=result[key]/report["final_rms_force"]-1)
    print(json.dumps(result),file=sys.stderr)
    assert abs(result["relative_error"]) < 1e-6
with open("pilot.tsv") as f:
    sites = list(csv.DictReader(f,delimiter="\t"))
assert len(set(s["sample_signs"] for s in sites))==6
with open("sites.tsv","x") as f:
    w = csv.writer(f,delimiter="\t",lineterminator="\n")
    w.writerow("site radius n_rms q_rms n_relative q_relative ratio alignment".split())
    for site in sites:
        centre = np.array([int(site["i"+d]) for d in "zyx"])
        for r in (2,4):
            off = np.indices((2*r+1,)*3).reshape(3,-1)-r
            ix = tuple((centre[:,None]+off[:,(off**2).sum(axis=0)<=r*r])%N)
            n,q = (g[(slice(None),)+ix] for g in (gn,gq))
            u,v = (g-g.mean(axis=1,keepdims=True) for g in (n,q))
            cos = (u*v).sum()/np.linalg.norm(u)/np.linalg.norm(v)
            assert abs(cos)<=1+1e-12
            w.writerow([site["sample_signs"],r,rms(n),rms(q),rms(u),rms(v),rms(v)/rms(u),cos])
print(json.dumps(result,indent=2,allow_nan=False))
