"""Compare the two ESO galaxies at fixed locations, without observed velocities."""
import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from eso_pair_sources import CONFIGS, RADII, RAYS, TARGETS
from ngc1744_source import deposit, write_map, BOX_KPC, SIZE, PITCH, UNIT_DENSITY, UNIT_LENGTH_CM
from ngc1744_forces import sample, relative
from ddo52_fixed_field import (A0_CGS, M_PER_KPC, UNITS_TIME_S, contrast_weights, density_reference,
                               discrete_reference, dm_v2, halo_parameters, write_csv)
from ngc1744_rar import empirical_rar


def evaluate(radii, newton, qumond, nfw, paired):
    """All three rings and all eleven pairs are necessary, in each frame separately."""
    if not (np.isfinite([newton,qumond,nfw]).all() and newton.shape==(len(radii),64)
            and paired.shape==(len(radii),11) and paired.dtype==bool):
        raise ValueError("Missing field samples or ray masks")
    triples, weights = contrast_weights(np.log10(radii),2)
    for idx,w in zip(triples,weights,strict=True):
        def bend(pairs):
            return float(w @ (pairs[:,0,:]-pairs[:,1,:]).mean(axis=1))
        g,q,h = [v[idx][:,RAYS] for v in (newton,qumond,nfw)]
        gap = bend(q-h)
        np.testing.assert_allclose(gap,bend(q-g),rtol=1e-10,atol=1e-23)
        valid = bool((g>0).all())
        mismatch = leakage = excess = None
        if valid:
            mismatch = float(np.max(abs(np.log10(g[:,0,:]/g[:,1,:]))))
            empirical = empirical_rar(g)
            leakage = bend(empirical-g)
            excess = bend(q-empirical)
            np.testing.assert_allclose(leakage+excess,gap,rtol=1e-10,atol=1e-23)
        covered = bool(paired[idx].all())
        yield dict(middle_arcsec=int(RADII[idx[1]]),middle_kpc=float(radii[idx[1]]),
                   coverage=covered,positive=valid,mismatch_dex=mismatch,
                   pass_003=covered and valid and mismatch<=.03,
                   pass_005=covered and valid and mismatch<=.05,
                   qumond_minus_nfw_ms2=gap,empirical_minus_newton_ms2=leakage,
                   qumond_minus_empirical_ms2=excess)


def aggregate(tables):
    grouped = list(zip(*tables,strict=True))
    if len(grouped)!=9 or any(len({r["middle_arcsec"] for r in rows})!=1 for rows in grouped):
        raise ValueError("Incompatible angular selections")
    counts = {key:sum(all(r[key] for r in rows) for rows in grouped)
              for key in ("coverage","positive","pass_003","pass_005")}
    common = [rows for rows in grouped if all(r["coverage"] and r["positive"] for r in rows)]
    best = min(((max(r["mismatch_dex"] for r in rows),rows[0]["middle_arcsec"])
                for rows in common),default=(None,None))
    return dict(covered=counts["coverage"],positive=counts["positive"],
                inward_covered=len(common),min_worst_dex=best[0],best_middle_arcsec=best[1],
                passed_003=counts["pass_003"],passed_005=counts["pass_005"])


def solve(path, radii, mesh, scale, *, ml=.5, capture=None):
    if not np.isfinite(ml) or ml<=0:
        raise ValueError("Need a finite positive stellar normalization")
    with np.load(path) as z:
        paired = z["paired"]
        stars = deposit(*z["stars_xy"],z["stars_msun"]*(ml/.5))
        gas = deposit(*z["gas_xy"],z["gas_msun"])
    masses = [stars.sum(),gas.sum()]
    source = dict(box_kpc=BOX_KPC,pixels_per_axis=SIZE,step_kpc=PITCH,unit_density_g_cm3=UNIT_DENSITY,
                  unit_length_cm=UNIT_LENGTH_CM,exponential_heights_kpc=[.30,.20])
    geometry = dict(unit_length_cm=UNIT_LENGTH_CM*scale)
    with TemporaryDirectory(dir=".") as tmp:
        packed = Path(tmp)/"source.dat.gz"
        write_map(packed,stars,gas,size=SIZE,pitch=PITCH)
        density = density_reference(packed,source,mesh,masses,box_scale=scale)
    newton,qumond = discrete_reference(density,1/mesh,A0_CGS*UNITS_TIME_S**2/geometry["unit_length_cm"])
    baryons,cn = sample(newton,radii,geometry)
    prediction,cq = sample(qumond,radii,geometry)
    if capture is not None:
        capture(geometry,newton,qumond,baryons,prediction,cn,cq)
    del density,newton,qumond
    halo = halo_parameters(masses[0],0.,0.)
    extra = dm_v2(radii,*halo)*1e6/(radii*M_PER_KPC)
    if np.any(extra<=0):
        raise ValueError("Invalid halo")
    params = dict(stellar_msun=masses[0],gas_msun=masses[1],m200_msun=halo[0],
                  r200_kpc=halo[1],c200=halo[2],origin_newton_ms2=np.linalg.norm(cn),
                  origin_qumond_ms2=np.linalg.norm(cq))
    for frame,g,q in (("raw",baryons[0],prediction[0]),
                      ("relative",relative(baryons,cn)[0],relative(prediction,cq)[0])):
        h = g+extra[:,None]
        curves = []
        for k,r in enumerate(radii):
            medians = np.median([g[k],q[k],h[k]],axis=1)
            speeds = [float(np.sqrt(a*r*M_PER_KPC)/1000) if a>0 else None for a in medians]
            curves.append(dict(radius_arcsec=int(RADII[k]),radius_kpc=r,pairs=int(paired[k].sum()),
                               newton_kms=speeds[0],qumond_kms=speeds[1],nfw_kms=speeds[2]))
        yield frame,params,curves,list(evaluate(radii,g,q,h,paired))

def run(root,output,mesh=256,scale=1,*,targets=TARGETS):
    output.mkdir()
    if (mesh,scale) not in ((256,1),(512,1),(512,2)):
        raise ValueError("Unsupported grid")
    catalog = json.loads((root/"sources.json").read_text())
    params, curves, contrasts, counts = [], [], [], []
    for label,(_,_,_,_,d) in targets.items():
        radii = RADII*catalog[label]["kpc_arcsec"]
        np.testing.assert_allclose(radii,RADII*d*1000*np.deg2rad(1/3600))
        groups = {}
        for origin in ("kin","p3"):
            for cfg in CONFIGS:
                key = dict(galaxy=label,origin=origin,map=cfg)
                path = root/f"{label}_{cfg}_{origin}.npz"
                for frame,meta,profile,table in solve(path,radii,mesh,scale):
                    if frame=="raw":
                        params.append(dict(**key,**meta))
                    curves.extend(dict(**key,frame=frame,**r) for r in profile)
                    contrasts.extend(dict(**key,frame=frame,**r) for r in table)
                    groups[origin,cfg,frame] = table
                print(key,flush=True)
        for origin in ("kin","p3","both"):
            for cfg in (*CONFIGS,"both"):
                rows = [v for (a,b,_),v in groups.items() if origin in (a,"both") and cfg in (b,"both")]
                counts.append(dict(galaxy=label,origin=origin,map=cfg,**aggregate(rows)))
    for name,records in (("parameters",params),("curves",curves),("contrasts",contrasts),("counts",counts)):
        write_csv(output/(name+".csv"),records)
    (output/"grid.json").write_text(json.dumps(dict(mesh=mesh,box_kpc=BOX_KPC*scale,
                                     pitch_kpc=BOX_KPC*scale/mesh),indent=2)+"\n")


if __name__=="__main__":
    run(Path(sys.argv[1]),Path(sys.argv[2]),*map(int,sys.argv[3:]))
