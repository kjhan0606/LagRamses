"""Reproject DDO 133 sky maps before solving the field at three inclinations."""
from pathlib import Path
import sys
import numpy as np
from ddo133_maps import (photometry, stellar, radio, axes, positions, register, balanced,
                         support, CENTER, INCLINATION_DEG, GASES, LIGHTS, CASES, write_csv)
from ddo133_mass import ML, measure, NATIVE
from ddo133_velocity import grid, FACT, RADIAL, squared_speeds, OUTER, ALL, TYPES

ANGLES = np.array([-2.,0.,2.])+INCLINATION_DEG


def project(source,p,stars,inputs,inc):
    origin,pa = source
    centre = p["p3"] if origin=="p3" else CENTER
    rot = axes(inc,pa)
    inner,tail = [register(positions(sky,centre,rot),m) for sky,m in stars]
    result = dict(cut=inner,extended=inner+tail)
    coverage = []
    for name,(sky,m,wcs,positive) in inputs.items():
        xy = positions(sky,centre,rot)
        r = np.hypot(*xy)
        edges = np.r_[0.,np.arange(16.5,r.max()+11.01,11.)]
        mass,_ = balanced(r,m,edges)
        result[name] = register(xy,mass)
        np.testing.assert_allclose(mass.sum(),m.sum(),rtol=1.e-10)
        pairs = support(wcs,positive,centre,rot)[OUTER]
        coverage.append(dict(origin=origin,pa=pa,inc=inc,gas=name,min_pairs=pairs.sum(axis=1).min(),
                             possible=pairs.shape[1],mass=mass.sum()))
    return result,coverage


def run(images,root,job,out,n):
    p = photometry(images/"s4g")
    stars = stellar(p)
    inputs = {g:radio(images,g) for g in GASES}
    out.mkdir()
    curves,checks,coverage = {},[],[]
    with np.load(root/f"ddo133_velocity_{job}_{n}/products/speeds.npz") as ref:
        for k,inc in enumerate(ANGLES):
            maps,rows = project(CASES[n],p,stars,inputs,inc)
            coverage.extend(rows)
            for im,ml in enumerate(ML):
                for light in LIGHTS:
                    st = maps[light]*(ml/.5)
                    _,h = grid(st.sum(),ml,"assigned")
                    for gas in GASES:
                        fields,_ = measure(st,maps[gas],"base",None,"")
                        q,g = [fields[name+"_mean"][1]*RADIAL*FACT for name in ("q","g")]
                        v = np.sqrt(squared_speeds(q,g,h)[:,NATIVE[OUTER]])
                        if not np.isfinite(v).all() or (v<=0).any():
                            raise ValueError("Invalid speed")
                        key = f"{im}_{light}_{gas}"
                        old = ref[key+"_base_assigned"][ALL.index("point"),TYPES.index("mean")]
                        if k==1:
                            np.testing.assert_allclose(old,v,atol=1.e-10,rtol=1.e-11)
                        curves[f"{k}_{key}"] = v
                        checks.append(dict(inc=inc,ml=ml,light=light,gas=gas,stellar=st.sum(),
                                           q_change=abs(v[0]-old[0]).max(),
                                           halo_change=abs(v[1:]-old[1:]).max()))
                        print(n,inc,key,flush=True)
    if len(curves)!=36:
        raise ValueError("Incomplete field set")
    np.savez_compressed(out/"curves.npz",**curves)
    write_csv(out/"checks.csv",checks)
    write_csv(out/"coverage.csv",coverage)


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),Path(sys.argv[4]),int(sys.argv[5]))
