"""Periodic DDO 154 disc fields without snapshots or rotation-curve fitting."""
import csv
import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np

from analyze_qumond_spherical_reference import UNITS_TIME_S
from ngc2403_external_halo import dm_v2
from ngc2403_fr02_periodic_boxes import KPC_CM, solve_disc
from ngc2403_radial_contrast import contrast_weights

GRIDS = ((64,256),(64,512),(64,1024),(128,1024))
TRIPLETS = {"catalogue": np.array([1.97,3.95,5.92]),
            "angular": np.array([120.,240.,360.])*4040*np.pi/648000}


def sources(folder):
    path = folder/"source_contract.json"
    baseline = json.loads(path.read_text())
    thick = json.loads((folder/"thick.json").read_text())
    halo = json.loads((folder/"halo.json").read_text())
    if (hashlib.sha256(path.read_bytes()).hexdigest()!=halo["inputs_sha256"]["source_contract"]
            or baseline["distance_mpc"]!=halo["distance_mpc"] or halo["distance_mpc"]!=4.04
            or baseline["stellar_mass_to_light"]!=.5 or baseline["unit_density_g_cm3"]!=1.e-24
            or not np.isclose(baseline["unit_length_cm"]/KPC_CM,64.,rtol=1.e-13,atol=0.)
            or baseline["gas_exp_scaleheight_code"]!=.2/64
            or thick!=dict(baseline,gas_exp_scaleheight_code=.65/64)):
        raise ValueError("Mismatched DDO 154 sources")
    anchors = halo["observations"]["SPARC"]["anchors"]
    if set(anchors)!={"sparc_m_l_0p5","zhang_photometry"}:
        raise ValueError("Unexpected anchor set")
    for cases in anchors.values():
        offsets = {(c["stellar_offset_dex"],c["concentration_offset_dex"]) for c in cases}
        if len(cases)!=9 or offsets!=set(product((-.15,0,.15),(-.11,0,.11))):
            raise ValueError("Incomplete halo grid")
    return (baseline,thick),anchors


def contrast(r,v):
    if not np.all(np.isfinite(v)&(v>0)):
        raise ValueError("Invalid speed")
    _,(w,) = contrast_weights(np.log10(r),1)
    return float(w@(2*np.log10(v)-np.log10(r)))


def run(folder, workers=4, *, bends=False, profiles=False):
    bends = bends or profiles
    inputs = folder/"inputs"
    sources_by_height, anchors = sources(inputs)
    stars,gas = (np.loadtxt(inputs/name,skiprows=1) for name in ("star_profile_code.dat","hi_profile_code.dat"))
    radii = np.concatenate(list(TRIPLETS.values()))
    if bends:
        import ddo154_bends
        sampled = ddo154_bends.sample(inputs/"angles.csv")
        radii = np.concatenate([radii,sampled[0]])
        extra = {}
    rows,fields = [],[]
    for source,(box,mesh) in product(sources_by_height,GRIDS):
        masses,vb,vq = solve_disc(stars,gas,source,.5,mesh//2,radii,UNITS_TIME_S,workers,
                                  dx=box/(64.*mesh))
        setting = dict(gas_height_kpc=64*source["gas_exp_scaleheight_code"],box_kpc=box,
                       mesh=mesh,cell_kpc=box/mesh)
        print(setting,masses,flush=True)
        if bends:
            extra[setting["gas_height_kpc"],(box,mesh)] = vb[6:],vq[6:]
        for j,(label,r) in enumerate(TRIPLETS.items()):
            ix = slice(3*j,3*j+3)
            q = contrast(r,vq[ix])
            fields.append(dict(**setting,triplet=label,radii_kpc=r.tolist(),stellar_mass_msun=masses[0],
                               gas_mass_msun=masses[1],baryon_kms=vb[ix].tolist(),qumond_kms=vq[ix].tolist(),
                               baryon_dex=contrast(r,vb[ix]),qumond_dex=q))
            for name,cases in anchors.items():
                for case in cases:
                    dark = dm_v2(r,case["dmo_m200c_msun"],case["r200c_kpc"],case["c200c"])
                    n = contrast(r,np.sqrt(vb[ix]**2+dark))
                    rows.append(dict(**setting,triplet=label,anchor=name,stellar_offset=case["stellar_offset_dex"],
                                     c_offset=case["concentration_offset_dex"],qumond_dex=q,nfw_dex=n,gap_dex=q-n))
    if bends:
        # Keep individual forces so that cancellations within the paired
        # bend can be measured without selecting new radii.
        with (folder/"ring_fields.json").open("x") as stream:
            json.dump([dict(height_kpc=h,box_kpc=l,mesh=n,radii_kpc=sampled[0].tolist(),
                            baryon_kms=b.tolist(),qumond_kms=q.tolist())
                       for (h,(l,n)),(b,q) in extra.items()],stream,indent=2,allow_nan=False)
        report = ddo154_bends.analyze(sampled, extra, anchors, GRIDS)
        with (folder/"bends.json").open("x") as stream:
            json.dump(report,stream,indent=2,allow_nan=False)
    if profiles:
        import ddo154_profile
        ddo154_profile.run(folder, sampled, extra, anchors, report)
    with (folder/"fields.json").open("x") as stream:
        json.dump(fields,stream,indent=2,allow_nan=False)
    with (folder/"gaps.csv").open("x",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    with (folder/"changes.csv").open("x",newline="") as stream:
        writer = None
        keys = ("triplet","anchor","stellar_offset","c_offset")
        grouped = {}
        for row in rows:
            group = grouped.setdefault(tuple(row[k] for k in keys),{})
            key = row["gas_height_kpc"],row["box_kpc"],row["mesh"]
            if key in group:
                raise ValueError("Duplicate grid for halo scenario")
            group[key] = row["gap_dex"]
        for identity,group in grouped.items():
            values = np.array([[group[height,box,mesh] for box,mesh in GRIDS]
                               for height in (.2,.65)])
            out = dict(zip(keys,identity))
            for h,key in enumerate(("thin","thick")):
                a,b,c,d = values[h]
                out.update({key+"_coarse_shift":b-a,key+"_fine_shift":c-b,key+"_box_shift":d-b})
            for (box,mesh),delta in zip(GRIDS,values[1]-values[0],strict=True):
                out[f"thick_minus_thin_{box}_{mesh}"] = delta
            out.update(min_gap_dex=values.min(),max_gap_dex=values.max())
            if writer is None:
                writer = csv.DictWriter(stream,fieldnames=list(out))
                writer.writeheader()
            writer.writerow(out)


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--bends", action="store_true")
    parser.add_argument("--profiles", action="store_true")
    run(Path.cwd(), **vars(parser.parse_args()))
