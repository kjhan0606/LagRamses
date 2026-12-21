"""Compare the original and paired alternative draws on fixed L11 cells."""
from pathlib import Path
from configparser import ConfigParser
import json
import numpy as np
from lcdm_g434_trace_density import grid


def stats(x,y):
    xx,yy,xy = [np.sum(t)/len(x) for t in (x*x,y*y,x*y)]
    ds = np.sum((y-x)**2)/len(x)
    np.testing.assert_allclose(ds,xx+yy-2*xy,atol=1e-12*(xx+yy),rtol=1e-10)
    return dict(original_rms=np.sqrt(xx),repeat_rms=np.sqrt(yy),
                change_rms=np.sqrt(ds),cosine=xy/np.sqrt(xx*yy),
                normalized_change=ds/(xx+yy))


meta = json.loads(Path("parent/normalization.json").read_text())
sel = np.load("fields/origin_L11.npy",allow_pickle=False).T
assert sel.sum()==3662336
offset = np.array(json.loads(Path("fields/summary.json").read_text())["11"]["start_xyz"])
xyz = np.column_stack(np.nonzero(sel))+offset
keys = np.ravel_multi_index((xyz//8).T,(256,)*3)
parents,ids,count = np.unique(keys,return_inverse=True,return_counts=True)
assert len(parents)==7153 and (count==512).all()
report = {}
for b,om in (("q",.0493017),("l",.315)):
    cfg = ConfigParser(interpolation=None)
    cfg.read(b+"/work/music.conf")
    np.testing.assert_allclose([cfg.getfloat("setup",key) for key in ("force_pnorm","vfact_scale")],
                               [meta["force_pnorm"],meta["factors"][b]["vfact_scale"]],rtol=1e-13,atol=0)
    assert cfg.getboolean("output","grafic_gas_only")==(b=="q")
    assert cfg.getboolean("setup","baryons")==(b=="l")
    t = np.loadtxt(b+"/transfer_z99.dat")
    assert t.shape[1]==13 and np.isfinite(t).all() and (np.diff(t[:,0])>0).all()
    assert t[0,0]<2*np.pi/100 and t[-1,0]>np.sqrt(3)*np.pi*2048/100
    if b=="q":
        np.testing.assert_array_equal(t[:,2],t[:,6])
        np.testing.assert_array_equal(t[:,11],t[:,12])
    def load(run,key):
        field,lo = grid(Path(run,b,"ics/level_011","ic_"+key),99,11,box_mpc_h=100.,omega_m=om)
        np.testing.assert_array_equal(lo,offset)
        assert field.T.shape==sel.shape
        data = field.T[sel].astype(float)
        assert np.isfinite(data).all()
        return data
    result = report[b] = {}
    for field,keys in (("density",["deltab"]),("velocity",["velbx","velby","velbz"])):
        full,blocks,local = [],[],[]
        for run in ("prior","."):
            assert (load(run,"refmap")==1).all()
            x = np.column_stack([load(run,k) for k in keys])
            x -= x.mean(axis=0)
            avg = np.column_stack([np.bincount(ids,weights=r)/512 for r in x.T])
            residual = x-avg[ids]
            np.testing.assert_allclose(np.sum(residual**2)+512*np.sum(avg**2),np.sum(x**2),rtol=1e-11)
            full.append(x)
            blocks.append(avg)
            local.append(residual)
        result[field]=dict(full=stats(*full),parent=stats(*blocks),within=stats(*local))
        np.testing.assert_allclose(result[field]["full"]["original_rms"],
            json.loads(Path("original.json").read_text())["total"][field][b],rtol=1e-11)
print(json.dumps(report,indent=2,allow_nan=False))
