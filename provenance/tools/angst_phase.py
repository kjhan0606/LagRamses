"""A fixed ring-mean baryonic acceleration test with deprojected VLA-ANGST images."""
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np

from angst_field import measure, solve, radii, read_csv, write_csv
from ngc2403_external_halo import M_PER_KPC


def turn(layer, k):
    x, y, m, height = layer
    u, v = ((x, y), (-y, x), (-x, -y), (y, -x))[k]
    return u, v, m, height


def average(layer):
    # Rotations about the original stellar centre. No interpolation of the sky map.
    parts = [turn(layer,k) for k in range(4)]
    x, y, m, h = layer
    u, v = (np.concatenate([p[i] for p in parts]) for i in range(2))
    w = np.tile(m/4,4)
    np.testing.assert_array_equal(u*u+v*v, np.tile(x*x+y*y,4))
    np.testing.assert_allclose(w.sum(),m.sum(),rtol=1e-13)
    return u,v,w,h


class RotationTest:
    def __init__(self):
        self.calls = []

    def __call__(self, sources, n, dx, unit, planes):
        assert planes is None
        gas, light = sources
        ag, al = average(gas), average(light)
        configs = dict(original=sources, gas90=[turn(gas,1),light],
                       gas180=[turn(gas,2),light],gas270=[turn(gas,3),light],
                       gas4=[ag,light],star4=[gas,al],both4=[ag,al],
                       rotate=[turn(gas,1),turn(light,1)])
        with ThreadPoolExecutor(max_workers=4) as pool:
            fields = dict(zip(configs,pool.map(lambda s: np.asarray(solve(s,n,dx,unit)),configs.values()),strict=True))
        # Verify rotation covariance of both nonlinear and linear 3D solutions.
        ref = fields["original"]
        np.testing.assert_allclose(fields["rotate"],np.roll(ref,90,axis=2),atol=2e-11,rtol=0)
        np.testing.assert_allclose(fields["both4"],np.roll(fields["both4"],90,axis=2),atol=2e-11,rtol=0)
        np.testing.assert_allclose(fields["both4"][0],np.mean([np.roll(ref[0],k,axis=1)
                                    for k in range(0,360,90)],axis=0),atol=2e-11,rtol=0)
        averaged = np.mean([fields[k] for k in ("original","gas90","gas180","gas270")],axis=0)
        np.testing.assert_allclose(fields["gas4"][0],averaged[0],atol=2e-11,rtol=0)
        np.testing.assert_allclose(fields["both4"][0]-fields["star4"][0],
                                   fields["gas4"][0]-ref[0],atol=2e-11,rtol=0)
        for value in fields.values():
            np.testing.assert_allclose(value[0].mean(1),ref[0].mean(1),atol=1e-11,rtol=0)
        fields["phase_mean"] = averaged
        self.calls.append((fields,unit))
        return tuple(ref)


def run(meta,images,maps):
    rings,curves = [],[]
    diagnostics = []
    np.testing.assert_array_equal(radii,[40,72,104])
    weights = np.array([-.5,1.,-.5])
    for mode, archive in (("base","1763985"),("wide","1763986"),("fine","1763987")):
        trial = RotationTest()
        assert Path(archive,"mode.txt").read_text().strip()==mode
        # Use the original nominal geometry and both stellar normalizations.
        rows,bank = measure(meta,images,maps,mode,export=False,field_solver=trial)
        assert len(rows)==12 and len(bank)==len(trial.calls)==4
        old = read_csv(Path(archive,"fields.csv"))
        with np.load(Path(archive,"rays.npz")) as archive_rays:
            for key,(values,unit) in zip(bank,trial.calls,strict=True):
                np.testing.assert_allclose(bank[key],archive_rays[key],rtol=0,atol=1e-11)
                name, ml, shift = key.split("_")
                assert shift=="0"
                original = [r for r in old if r["name"]==name and r["ml"]==ml and r["sky"]=="0"]
                assert [int(r["arcsec"]) for r in original]==radii.tolist()
                bar,q,nfw = bank[key].mean(2)
                for row,b,u,d in zip(original,bar,q,nfw,strict=True):
                    np.testing.assert_allclose([float(row[k]) for k in ("bar","qumond","nfw")],
                                               [b,u,d],atol=1.e-11,rtol=0)
                meta_row = dict(mode=mode,galaxy=name,ml=ml)
                kpc = radii*unit
                for choice,v in values.items():
                    b,u = v.mean(2)
                    assert np.min(v.mean(2))>0
                    contrast = q-u
                    # In units of 10^-12 m/s^2. The fixed halo term cancels.
                    curves.append(dict(**meta_row,change=choice,centre=100*contrast[1],
                        neighbours=-50*(contrast[0]+contrast[2]),response=100*(weights@contrast),
                        original=100*(weights@(q-nfw)),altered=100*(weights@(u-(nfw+b-bar)))))
                    dv = (np.sqrt(q)-np.sqrt(u))*np.sqrt(kpc*M_PER_KPC*1.e-16)
                    for j,r in enumerate(radii):
                        rings.append(dict(**meta_row,change=choice,arcsec=r,kpc=kpc[j],
                            gbar=100*b[j],q=100*u[j],nfw=100*(nfw[j]+b[j]-bar[j]),
                            db=100*(bar[j]-b[j]),dq=100*contrast[j],fraction=contrast[j]/q[j],
                            dex=np.log10(q[j]/u[j]),dv_kms=dv[j]))
                gm = np.stack([values[k][1].mean(1) for k in ("original","gas90","gas180","gas270")])
                diagnostics.append(dict(**meta_row,
                    phase_span_fraction=((gm.max(0)-gm.min(0))/q).tolist(),
                    phase_bias_fraction=((gm.mean(0)-values["gas4"][1].mean(1))/q).tolist()))
    assert len(curves)==108 and len(rings)==324
    np.testing.assert_allclose([p["response"] for p in curves],
                               [p["original"]-p["altered"] for p in curves],atol=1e-9,rtol=0)
    write_csv(Path("rings.csv"),rings)
    write_csv(Path("curvature.csv"),curves)
    report = dict(max_db=max(abs(p["db"]) for p in rings),tests=diagnostics)
    Path("summary.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print("ANGST_PHASE_VERIFIED")


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
