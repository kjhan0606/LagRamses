"""Peculiar acceleration in common octets before the first hydro update."""
from pathlib import Path
import json
import numpy as np
from sample import sample, grid
from lcdm_g434_displaced import clearance

def rms(x):
    return float(np.sqrt(np.mean(np.sum(x*x,axis=-1))))

def stat(q,n,l):
    d,g,b = q-l,q-n,n-l
    np.testing.assert_allclose(g+b,d,rtol=1.e-12,atol=1.e-24)
    den = np.mean(np.sum(d*d,axis=-1))
    cross = 2*np.mean(np.sum(g*b,axis=-1))
    np.testing.assert_allclose(den,rms(g)**2+rms(b)**2+cross,rtol=1.e-12,atol=0.)
    assert den>0 and rms(n)>0
    return dict(q=rms(q),n=rms(n),l=rms(l),d=rms(d),g=rms(g),b=rms(b),
                q_over_n=rms(q)/rms(n),cross=cross,
                projection=np.mean(np.sum(g*d,axis=-1))/den)

def centre(v):
    return v-v.mean(axis=(0,1),keepdims=True)

def internal(v):
    return v-v.mean(axis=1,keepdims=True)

def gradient(v):
    # Trace of the linear acceleration fit across an octet (one-cell spacing).
    signs = ((np.arange(8)[:,None]>>np.arange(3))%2)*2-1
    return -(v*signs).sum((1,2))/4

def report(selection):
    q,n,l = [forces[m][selection] for m in "qnl"]
    v = [internal(x) for x in (q,n,l)]
    tq,tn,tl = [gradient(x) for x in v]
    return dict(octets=int(selection.sum()),bulk_removed=stat(centre(q),centre(n),centre(l)),
                within_octet=stat(*v),gas_std={m:delta[m][selection].std() for m in "ql"},
                signed_compression_ms2_per_cell=dict(q=float(tq.mean()),n=float(tn.mean()),l=float(tl.mean())),
                same_compression_sign_qn=float(np.mean(tq*tn>0)))

forces,delta,meta = {},{},{}
for m in "qnl":
    root = Path(m)
    cells,d,g,s = sample(root,m,8 if m=="l" else 16)
    assert s==json.loads((root/"sample.json").read_text())
    assert json.loads((root/"checked.json").read_text())["model"]==m
    if m=="q":
        reference = cells
        units = np.array([s["a"],s["length_cm"],s["time_s"]])
    np.testing.assert_array_equal(cells,reference)
    np.testing.assert_allclose([s["a"],s["length_cm"],s["time_s"]],units,rtol=2.e-6,atol=0)
    np.testing.assert_allclose(units[1:],[units[0]*100*3.08e24/.6736,units[0]**2*3.08e24/6.736e6],
                               rtol=2.e-6,atol=0)
    meta[m] = s
    delta[m] = d.reshape(-1,8)
    forces[m] = g.reshape(-1,8,3)

np.testing.assert_array_equal(delta["n"],delta["q"])
assert not np.array_equal(delta["l"],delta["q"])
mask,off = grid(Path("l/ic13/ic_refmap"),99,13,box_mpc_h=100.)
pos = reference[::8]//2-off
depth = clearance(mask)[tuple(pos.T[::-1])]
assert depth.min()==0 and depth.max()>=16
synthetic = -((np.arange(8)[:,None]>>np.arange(3))%2).astype(float)
np.testing.assert_allclose(gradient(internal(synthetic[None]+1000.)),3.)
bands = dict(all=np.ones(len(depth),bool),edge=depth<2,near=(depth>=2)&(depth<8),
             middle=(depth>=8)&(depth<16),interior=depth>=16)
assert np.all(np.sum(list(bands.values())[1:],axis=0)==1)
out = {name:report(sel) for name,sel in bands.items()}
print(json.dumps(dict(records=meta,level=14,cell_pc=units[1]/16384/3.085677581491367e18,
                      depth_unit="L13 complete layers",bands=out),indent=2,allow_nan=False))
