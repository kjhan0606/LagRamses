"""Model fields and rotation curves for a fixed NGC 5068 projection and spatial origin."""
from pathlib import Path
import sys

import numpy as np

from eso_pair_forces import solve
from eso_pair_ml import component, limits
from mhongoose_n5068 import CONFIGS, RADII, RAYS, PLANES, ORIGINS, SCALE, write_csv
from mhongoose_projection import INDEX, BEND, M_PER_KPC, dm_v2
from ngc1744_forces import relative

CASES = tuple((plane, centre) for plane in PLANES for centre in ORIGINS)
MESHES = (256,512)


def log_bend(g):
    """Bend of the log azimuthal median force, only where every ray points inward."""
    if g.shape != (13,64) or not np.isfinite(g).all():
        raise ValueError("Expected full annuli")
    centre = np.median(g, axis=1)
    ok = np.all(g>0, axis=1)
    y = np.log10(np.where(ok,centre,np.nan))
    return np.sum(y[INDEX]*BEND, axis=1)


def solve_one(root, out, index):
    plane, origin = CASES[index]
    out.mkdir()
    masses, curves, bends, bound, stored = [], [], [], [], {}
    radii = RADII*SCALE
    for mesh in MESHES:
        ss = None
        gas, masks = [], []
        for cfg in CONFIGS:
            key = dict(plane=plane, origin=origin, map=cfg, mesh=mesh)
            prefix = f"{mesh}_{cfg}_"
            path = root/f"{plane}_{origin}_{cfg}.npz"
            with np.load(path) as f:
                if ss is None:
                    points, light = f["stars_xy"], f["stars_msun"]
                    ss = component(points,light,True,mesh,1,radii)
                else:
                    np.testing.assert_array_equal(points, f["stars_xy"])
                    np.testing.assert_array_equal(light, f["stars_msun"])
                sg = component(f["gas_xy"],f["gas_msun"],False,mesh,1,radii)
                gas.append(sg)
                tracer, clean = f["paired"], f["safe"]
                masks.append(tracer)
                gm = f["gas_msun"].sum()
            stored[prefix+"stars"] = ss
            stored[prefix+"gas"] = sg
            stored[prefix+"paired"] = tracer
            stored[prefix+"clean"] = clean

            def capture(geom, newton, qumond, baryons, prediction, cn, cq):
                for label, values, centre in (("g",baryons,cn), ("q",prediction,cq)):
                    stored[prefix+label] = np.stack((values[0],relative(values,centre)[0]))
                    stored[prefix+label+"_centre"] = centre
            for frame,p,profiles,rows in solve(path,radii,mesh,1,ml=.5,capture=capture):
                np.testing.assert_allclose([p["gas_msun"],p["stellar_msun"]],[gm,light.sum()],rtol=1.e-10)
                j = int(frame=="relative")
                field = stored[prefix+"g"][j]
                q = stored[prefix+"q"][j]
                h = field+(dm_v2(radii,p["m200_msun"],p["r200_kpc"],p["c200"])*1.e6/(radii*M_PER_KPC))[:,None]
                np.testing.assert_allclose(field[:,RAYS],ss[j]+sg[j],rtol=1.e-9,atol=1.e-23)
                if not j:
                    diff = np.abs(stored[prefix+"g"][:,:,RAYS]-ss-sg).max()
                    masses.append(dict(**key,max_error_ms2=diff,**p))
                profiles_by_model = {"g":field,"q":q,"h":h}
                for i,row in enumerate(profiles):
                    extra = {n+"_inward":int(np.sum(a[i]>0)) for n,a in profiles_by_model.items()}
                    curves.append(dict(**key,frame=frame,**row,**extra))
                result = {n:log_bend(arr) for n,arr in profiles_by_model.items()}
                for i,record in enumerate(rows):
                    if record["middle_arcsec"]!=RADII[i+2]:
                        raise ValueError("Wrong ring")
                    vals = {n+"_bend_dex":float(arr[i]) if np.isfinite(arr[i]) else None
                            for n,arr in result.items()}
                    delta = result["q"][i]-result["h"][i]
                    bends.append(dict(**key,frame=frame,**record,clean=clean[INDEX[i]].all(),
                                      **vals,delta_dex=float(delta) if np.isfinite(delta) else None))
            print(plane,origin,mesh,cfg,flush=True)
        for record in limits(np.stack(gas),np.stack((ss,ss)),np.stack(masks)):
            bound.append(dict(plane=plane,origin=origin,mesh=mesh,**record))
    if (len(masses),len(curves),len(bends),len(bound))!=(4,104,72,18):
        raise ValueError("Incomplete run")
    for name, rows in (("parameters",masses),("curves",curves),("bends",bends),("limits",bound)):
        write_csv(out/(name+".csv"),rows)
    np.savez_compressed(out/"fields.npz",**stored)


if __name__=="__main__":
    solve_one(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]))
