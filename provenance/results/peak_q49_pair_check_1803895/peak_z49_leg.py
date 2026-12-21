"""Schedules and identity checks for the calibrated L14 QUMOND continuation."""
from pathlib import Path
import hashlib
import json
import math
import re
import sys

import h5py
import numpy as np

STEPS = (320,400,480,560,621)
ROUTES = {"l_PP":{1789313:3,1796032:3,1796621:4},"q_PP":{1790730:3,1797577:3}}
TEMPLATE = "0327e239ae0fbb58e089eb14046ea355104ee10748afb08288f356f6c5449a04"


def schedule(site, origin, stop):
    first = ROUTES[site][origin]
    i = STEPS.index(stop)
    assert i>0
    return STEPS[i-1],stop,first+i


def deck(raw,site,origin,stop):
    assert hashlib.sha256(raw.encode()).hexdigest()==TEMPLATE
    start,stop,num = schedule(site,origin,stop)
    for key,before,after in (("nrestart",3,num-1),("nstepmax",622,stop+1),("foutput",621,stop)):
        assert raw.count(f" {key}={before}\n")==1
        raw = raw.replace(f" {key}={before}\n",f" {key}={after}\n")
    assert [s for s in range(start,stop+1) if s%stop==0]==[stop]
    return raw


def clock(log, anchors):
    rows = re.findall(r"RAR_GLOBAL_INVENTORY_V1\s*after_native_birth\s+(\d+)\s+(\S+)",log)
    assert [int(i) for i,a in rows]==list(range(621))
    a = [.01]+[float(x) for i,x in rows]
    assert all(y>x for x,y in zip(a,a[1:])) and a[620]<.02<=a[621]
    for k,v in anchors["scale_factors"].items():
        assert math.isclose(a[int(k)],v,rel_tol=1.e-12)
    return dict(scale_factors={str(i):x for i,x in enumerate(a)})


def check_clock(start,stop,epochs,c):
    assert len(epochs)==stop-start+1
    ref = c["scale_factors"]
    # The last update overlaps the next leg, beyond the saved state.
    np.testing.assert_allclose(epochs[:-1],[ref[str(k)] for k in range(start+1,stop+1)],
                               rtol=1.e-11,atol=0)
    assert epochs[-1]>epochs[-2]
    if stop<621:
        np.testing.assert_allclose(epochs[-1],ref[str(stop+1)],rtol=1.e-11,atol=0)
    else:
        assert epochs[-3]<.02<=epochs[-2]


def boundary(root,site,num,step,c):
    prefix = root/f"output_{num:05d}"
    assert (prefix/"COMPLETE").read_text().strip()==f"{num:05d}"
    f = prefix/f"data_{num:05d}.h5"
    info = json.loads((root/"summary.json").read_text())
    assert info["checkpoint_step"]==step and info["max_residual"]<=1.e-9
    assert f.stat().st_size==info["checkpoint"]["bytes"]<2**35
    assert min(info["checkpoint"]["minimum"][:2])>0
    with h5py.File(f) as h:
        def attr(key):
            return np.asarray(h["header"].attrs[key]).item()
        assert attr("nstep_coarse")==attr("qumond_source_generation")==step
        assert attr("qumond_birth_level")==attr("nlevelmax")==14 and attr("ncpu")==16
        assert attr("qumond_source_mode")=={"l_PP":63,"q_PP":127}[site]
        if site=="q_PP":
            assert attr("qumond_sink_cloud_width")==attr("qumond_particle_cloud_width")==2**-13
        np.testing.assert_allclose([attr("aexp"),info["aexp"]],c["scale_factors"][str(step)],rtol=1.e-11,atol=0)
        assert math.isclose(attr("time"),info["time"],abs_tol=1.e-11,rel_tol=0)
    return info


if __name__=="__main__":
    assert __debug__
    site,origin,stop,prior = sys.argv[1:]
    origin,stop = int(origin),int(stop)
    start,stop,num = schedule(site,origin,stop)
    c = json.loads(Path("clock.json").read_text())
    assert Path("effective.nml").read_text()==deck(Path("template.nml").read_text(),site,origin,stop)
    assert Path(f"output_{num-1:05d}").samefile(Path(prior)/f"output_{num-1:05d}")
    parent = boundary(Path(prior),site,num-1,start,c)
    if start>320:
        assert Path(prior,"effective.nml").read_text()==deck(Path("template.nml").read_text(),site,origin,start)
        check_clock(STEPS[STEPS.index(start)-1],start,parent["epochs"],c)
    print(start,stop,f"{num-1:05d}",f"{num:05d}")
