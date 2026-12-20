"""Compare the same gas rotations across eight geometries and two imaging choices."""
import json
import os
from pathlib import Path
import sys
from itertools import product

import numpy as np

from angst_field import measure, solve, radii, write_csv
from angst_phase import average, turn
from ngc2403_external_halo import M_PER_KPC

GEOMETRY = list(product(("1_25p5","1_26p5","2_25p5","2_26p5"),("0.2","0.0")))


def run(meta, images, maps):
    rank = int(os.environ["SLURM_PROCID"])
    assert int(os.environ["SLURM_NTASKS"]) == len(GEOMETRY)
    iso,thick = GEOMETRY[rank]
    output = []
    for image in ("natural","robust"):
        calls = []
        def evaluate(sources, n, dx, unit, planes):
            gas,star = sources
            assert n==192 and dx==8 and planes is None
            force = np.array([solve([g,star], n, dx, unit) for g in
                              (gas,turn(gas,1),turn(gas,2),turn(gas,3),average(gas))])
            assert force.shape==(5,2,3,360)
            np.testing.assert_allclose(force[:4,0].mean(0),force[4,0],atol=1e-11,rtol=0)
            b,q = force.mean(axis=-1).transpose(1,0,2)
            assert min(b.min(),q.min())>0
            assert np.max(abs(b-b[0]))<1e-11
            calls.append((b,q,unit))
            return tuple(force[0])
        rows,bank = measure(meta,images,maps,"base",iso,thick,export=False,
                            field_solver=evaluate, gas_weighting=image)
        assert len(bank)==len(calls)==4 and len(rows)==12
        with np.load("old_rays.npz") as old:
            for key,(b,q,unit) in zip(bank,calls,strict=True):
                name,ml,sky = key.split("_")
                assert sky=="0"
                if image=="natural":
                    np.testing.assert_allclose(bank[key],old[f"{iso}_{thick}_{key}"],atol=1e-11,rtol=0)
                target = q[0]
                dv = (np.sqrt(target)-np.sqrt(q[4]))*np.sqrt(radii*unit*M_PER_KPC*1e-16)
                for j,a in enumerate(radii):
                    t = target[j]
                    native = q[:4,j]
                    v = dict(iso=iso,thickness=thick,weighting=image,name=name,ml=ml,arcsec=int(a),
                           bar=b[0,j]*100,qumond=t*100,rotated180=q[2,j]*100,averaged=q[4,j]*100,
                           db_max=np.max(abs(b[:,j]-b[0,j]))*100,
                           original_minus_average=(t-q[4,j])*100,
                           phase_span=(native.max()-native.min())/t, dv_kms=dv[j],
                           alignment=(t-native.mean())/t, nonlinearity=(native.mean()-q[4,j])/t,
                           response=(t-q[4,j])/t)
                    np.testing.assert_allclose(v["response"],v["alignment"]+v["nonlinearity"],atol=1e-14)
                    output.append(v)
    Path(f"trial_{rank}.json").write_text(json.dumps(output,allow_nan=False))


def combine():
    rows = []
    for i,pair in enumerate(GEOMETRY):
        part = json.loads(Path(f"trial_{i}.json").read_text())
        assert len(part)==24 and all((p["iso"],p["thickness"])==pair for p in part)
        rows.extend(part)
    report = []
    for name,a in product(("DDO99","DDO190"),map(int,radii)):
        sub = [p for p in rows if p["name"]==name and p["arcsec"]==a]
        assert len(sub)==32
        assert len({(p["iso"],p["thickness"],p["ml"],p["weighting"]) for p in sub})==32
        ranges = {}
        for k in ("response","phase_span","dv_kms","alignment","nonlinearity"):
            values = [p[k] for p in sub]
            ranges[k] = [min(values),max(values)]
        report.append(dict(name=name,arcsec=a,ranges=ranges))
    write_csv(Path("results.csv"),rows)
    print(json.dumps(dict(max_db=max(p["db_max"] for p in rows),rings=report),indent=2,allow_nan=False))


if __name__=="__main__":
    if len(sys.argv)>1:
        run(*map(Path,sys.argv[1:]))
    else:
        combine()
