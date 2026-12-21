"""Test how changing the MUSIC fine region changes the overlapping input fields."""
from pathlib import Path
import json
import numpy as np
from lcdm_g434_trace_density import grid
from lcdm_g434_displaced import clearance
from qumond_peak_zoom_registration import shift

def read(folder, b, level, key):
    return grid(Path(folder,b,"ics",f"level_{level:03d}","ic_"+key),99,level,
                box_mpc_h=100.,omega_m=.315 if b=="l" else .0493017)

def compare(x,y):
    u = x-x.mean(axis=0)
    v = y-y.mean(axis=0)
    def rms(d):
        return np.sqrt(np.mean(np.sum(d*d,axis=1)))
    return dict(old=rms(u),new=rms(v),change=rms(v-u),fraction=rms(v-u)/rms(u),
                cosine=np.sum(u*v)/np.sqrt(np.sum(u*u)*np.sum(v*v)),
                mean_shift=(y-x).mean(axis=0).tolist())

paths = ["zoom/original","zoom"]
offsets = np.stack([shift(Path(s,"l/music.log")) for s in paths])
mask,origin = read(paths[0],"l",13,"refmap")
ij = np.argwhere(mask)
assert len(ij)==1124135
depth = clearance(mask)[tuple(ij.T)]
coarse = ij[:,::-1]+origin
fine = (coarse[:,None,:]*2+np.indices((2,)*3).reshape(3,-1).T).reshape(-1,3)
assert len(fine)==8993080
old_parent = (coarse//32-offsets[0]+128-[15,226,88])%256-128
central = np.sum(old_parent**2,axis=1)<=1
assert central.sum()*8 == 7*64**3
regions = dict(all=depth>=0,edge=depth<2,interior=depth>=16,central=central)
report = dict(shift=offsets.tolist(),regions={})
for k,use in regions.items():
    report["regions"][k] = dict(cells=8*int(use.sum()))
for b in "ql":
    cubes = []
    for folder,delta in zip(paths, offsets-offsets[0], strict=True):
        m,o = read(folder,b,14,"refmap")
        pos = (fine+64*delta)%16384-o
        assert (pos>=0).all() and (pos<m.shape[::-1]).all()
        loc = tuple(pos.T[::-1])
        assert np.all(m[loc]==1)
        data = np.empty((len(fine),4))
        for idx,key in enumerate(("deltab","velbx","velby","velbz")):
            field,off = read(folder,b,14,key)
            np.testing.assert_array_equal(off,o)
            data[:,idx]=field[loc]
        assert np.isfinite(data).all() and data[:,0].min()>-1
        cubes.append(data)
    for k,use in regions.items():
        x,y = (cube[use.repeat(8)] for cube in cubes)
        report["regions"][k][b] = dict(contrast=compare(x[:,:1],y[:,:1]),
                                       velocity_kms=compare(x[:,1:],y[:,1:]))
    del cubes, x, y
print(json.dumps(report,indent=2,allow_nan=False))
