"""Localize the G451 level 8 velocity discrepancy using the signed uniform box."""
import json
import sys
from pathlib import Path

import numpy as np
from scipy.fft import fftn
from scipy.ndimage import maximum_filter

from g451_wave_pair import get_modes, FIELDS, OM, N
from lcdm_g434_trace_density import grid

# The unigrid reads a cached G434 realization already shifted by (-50,119,10).
# Its own no_shift setting prevents a second shift, not the original one.
SHIFT = (-110-(-50),98-119,56-10)


def noise(path):
    np.testing.assert_array_equal(np.fromfile(path,"<i4",3),[N]*3)
    return np.memmap(path,dtype="<f8",mode="r",offset=12,shape=(N,)*3)


def base(root,name):
    v,origin = grid(root/"ics/level_008"/name,99,8,omega_m=OM)
    assert v.shape==(N,)*3 and not origin.any() and np.isfinite(v).all()
    return v.T


def main(seed, ref):
    # Require exact phase registration for every entry, including outside the target.
    w = noise(seed/"q/wnoise_0008.bin")
    assert np.array_equal(w,np.roll(noise(ref/"g434/wnoise_0008.bin"),SHIFT,(0,1,2)))
    del w
    prior = json.loads(Path("control.json").read_text())
    j,k2,co,_ = get_modes(seed)
    ix = np.ix_(j,j,j)
    def project(x):
        return fftn(x)[ix]/N**3
    mask = base(seed/"q","ic_refmap")>0.5
    assert mask.sum()==8957
    near = maximum_filter(mask,size=9,mode="wrap")
    zones = {"marked":mask,"adjacent":near & ~mask,"remainder":~near}
    counts = {k:int(v.sum()) for k,v in zones.items()}
    assert sum(counts.values())==N**3
    cubes = {"prediction":co["original"]}
    for key in ("uniform","zoom",*zones):
        cubes[key] = np.zeros_like(cubes["prediction"])
    variances = {}
    for i,name in enumerate(FIELDS):
        a = np.roll(base(ref,name),SHIFT,(0,1,2)).astype(float)
        b = base(seed/"q",name).astype(float)
        cubes["zoom"][i] = project(b)
        cubes["uniform"][i] = project(a)
        diff = b-a
        variances[name] = dict(full_rms=np.sqrt(np.mean(b*b)),difference_rms=np.sqrt(np.mean(diff**2)),zones={})
        for key,m in zones.items():
            cubes[key][i] = project(np.where(m,diff,0.))
            variances[name]["zones"][key] = np.mean(diff[m]**2)
        del a,b,diff
    np.testing.assert_allclose(sum(cubes[s] for s in zones),cubes["zoom"]-cubes["uniform"],atol=5.e-16)
    results = dict(shift_xyz=SHIFT, counts=counts, raw=variances, bands={})
    for label,use in (("long",(k2>0)&(k2<=64)),("band",(k2>64)&(k2<=1024))):
        nhat = np.stack([np.broadcast_to(x,k2.shape)[use] for x in ix])/np.sqrt(k2[use])
        def measure(v):
            d = np.linalg.norm(v[0])
            parallel = (nhat*v[1:]).sum(axis=0)
            transverse = v[1:]-nhat*parallel
            return dict(density=d, speed=np.linalg.norm(v[1:]),
                        longitudinal=np.linalg.norm(parallel),transverse=np.linalg.norm(transverse))
        values = {name:v[:,use] for name,v in cubes.items()}
        for i,name in enumerate(FIELDS):
            st = prior["base"][name]["vs_original"][label]
            x = values["prediction"][i]
            np.testing.assert_allclose(np.linalg.norm(values["zoom"][i]-x)/np.linalg.norm(x),
                                       st["saved_error"],rtol=1e-7,atol=1e-11)
        delta = values["zoom"]-values["uniform"]
        record = {name:measure(v) for name,v in values.items()}
        for m in ("uniform","zoom"):
            record[m+"_minus_prediction"] = measure(values[m]-values["prediction"])
        record["zoom_minus_uniform"] = measure(delta)
        record["zone_projections"] = {
            name:np.vdot(values[name][1:],delta[1:]).real/np.linalg.norm(delta[1:])**2 for name in zones}
        np.testing.assert_allclose(sum(record["zone_projections"].values()),1.,atol=1e-8)
        assert record["prediction"]["transverse"] < 1.e-12*record["prediction"]["speed"]
        results["bands"][label] = record
        print(label,record,flush=True)
    Path("location.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main(Path(sys.argv[1]),Path(sys.argv[2]))
