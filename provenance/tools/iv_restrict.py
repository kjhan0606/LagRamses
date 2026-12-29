"""Check conservative restriction of the fine gas ICs to the published 128³ disc."""
import json
import sys
from pathlib import Path

import numpy as np

from ddo154_live_qumond_seed import block_mean, read_grafic


def fields(path, n):
    rho,u,v,w,p = [read_grafic(Path(path)/("ic_"+name),n) for name in "duvwp"]
    assert rho.min()>0. and p.min()>0.
    yield "rho",rho
    for axis,velocity in zip("xyz",(u,v,w)):
        yield "momentum_"+axis,rho*velocity
    yield "energy",1.5*p+.5*rho*(u*u+v*v+w*w)


if __name__=="__main__":
    checks = {}
    for (a,coarse),(b,fine) in zip(fields(sys.argv[1],128),fields("ic",256),strict=True):
        assert a==b and np.isfinite(coarse).all() and np.isfinite(fine).all()
        reduced = block_mean(fine,2)
        scale = np.abs(coarse).mean()
        if scale==0.:
            assert not np.any(fine)
            checks[a] = dict(exact_zero=True)
            continue
        error = np.abs(coarse-reduced)
        # GRAFIC primitive fields are float32. Momentum can cancel in a block.
        rms = np.sqrt(np.sum(error**2)/np.sum(coarse**2))
        peak = error.max()/np.abs(coarse).max()
        assert max(rms,peak,error.mean()/scale)<1.e-6
        checks[a] = dict(relative_L1=error.mean()/scale,relative_L2=rms,
                         normalized_peak=peak,coarse_mean=coarse.mean(),fine_mean=fine.mean())
    Path("restriction.json").write_text(json.dumps(checks,indent=2,allow_nan=False)+"\n")
