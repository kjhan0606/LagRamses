"""Test the velocity and density criteria independently of the force selection."""
import json
from pathlib import Path
import sys

import numpy as np
from peak_z9_flow import read_mesh, sample, N
from peak_z9_peaks import test, measure, masks, EPOCH


test()
mode, = sys.argv[1:]
old = json.loads(Path("prior.json").read_text())
epoch = {"early":.02000715729523397,"late":EPOCH}[mode]
assert old["mode"]==mode and old["epoch"]==epoch
with np.load("matches.npz",allow_pickle=False) as m:
    pos,v,n,dist = (m[key] for key in ("xyz","values","neighbours","nearest"))
assert len(pos)==old["all"]["n"] and np.all((pos>=0)&(pos<N))
assert np.unique(pos,axis=0).shape==pos.shape
assert np.all(v[:,:,:2]>0) and np.all(abs(np.log10(v[:,:,0]/v[:,:,1]))<=.03+1.e-12)
assert int((v>0).all(axis=(1,2)).sum())==old["all"]["all_inward"]
stats = {}
arrays = {"xyz":pos}
select = {}
for b in ("l","q"):
    cube,meta = read_mesh(b,epoch)
    table = []
    for r in (2,4):
        a = measure(cube,meta,pos,r) if len(pos) else np.empty((0,8))
        if len(pos):
            chk = sample(cube,meta,pos,r)
            np.testing.assert_allclose(chk,a[:,:2]-[1.,0.],atol=1e-12)
        arrays[b+str(r)] = a
        table.append(a)
    del cube
    select[b] = masks(table)
    stats[b] = dict(apertures={str(r):dict(max_C=float(a[:,1].max()) if len(a) else None,
                          max_density=float(a[:,0].max()) if len(a) else None)
                          for r,a in zip((2,4),table)},meta=meta)
shared = {}
for k in select["q"]:
    a,b = [select[t][k] for t in ("l","q")]
    shared[k] = dict(l=int(a.sum()),q=int(b.sum()),both=int(sum(a&b)),
                     stable_matches=int(sum(a&b&(n==6))),isolated=int(sum(a&b&(dist>8))))
np.savez_compressed("flow.npz",**arrays)
print(json.dumps(dict(epoch=epoch,mode=mode,n=len(pos),models=stats,counts=shared),
                 indent=2,allow_nan=False))
