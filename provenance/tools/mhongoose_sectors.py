"""Locate failures of a positive circular speed without retuning the centre or masking emitters."""
import csv
import gzip
import io
import json
from pathlib import Path
import sys

import numpy as np

from mhongoose_odd import CASES, path_to
from mhongoose_projection import CONFIGS, RADII, DIRECTIONS, SHAPE, INDEX, beam, beam_weights, vector_offset, write_csv
from mhongoose_envelopes import load


def summarize(rows):
    buffer = {}
    for row in rows:
        tag = ("galaxy","origin","frame","model","radius_arcsec","side")
        key = tuple(row[k] for k in tag)
        buffer.setdefault(key, []).append(row)
    for key, group in buffer.items():
        group = sorted(group, key=lambda r:(r["map"],r["mesh"],r["ml"],r["angle_deg"]))
        if len(group) != 88:
            raise ValueError("Need 8 cases at 11 azimuths")
        def grid(k):
            return np.array([r[k] for r in group]).reshape(8, 11)
        field = grid("g_ms2")
        frac = grid("nonpositive_light")
        if not np.all(np.isfinite(frac) & (frac >= 0) & (frac <= 1.+1.e-10)):
            raise ValueError("Invalid emitter weights")
        yield dict(zip(tag, key), paired=int(grid("paired").all(axis=0).sum()),
                   beams=int(grid("has_beam").all(axis=0).sum()),
                   outward_all=int((field<=0).all(axis=0).sum()),
                   outward_any=int((field<=0).any(axis=0).sum()),
                   affected_all=int((frac>0).all(axis=0).sum()),
                   affected_any=int((frac>0).any(axis=0).sum()),
                   majority_all=int((frac>.5).all(axis=0).sum()),
                   min_nonpositive=float(frac.min()), max_nonpositive=float(frac.max()),
                   min_g_ms2=float(field.min()), max_g_ms2=float(field.max()))


def analyze(base):
    groups, models, values, _, support, _, _ = load(base/"mhongoose_projection_1752377/products")
    for index,(gal, origin) in enumerate(CASES):
        src = path_to(base,gal)
        meta = json.loads((src/"sources.json").read_text())[gal]
        archive = base/f"mhongoose_odd_1752289_{index}/products/samples.npz"
        with np.load(archive) as stored:
            if str(stored["galaxy"])!=gal or str(stored["origin"])!=origin:
                raise ValueError("Mismatched centres")
            targets = stored["radii_kpc"][:,None,None,None]*DIRECTIONS[None]
            for cfg in CONFIGS:
                with np.load(src/f"{gal}_{cfg}_{origin}.npz") as data:
                    pts, flux = data["gas_xy"].T, data["gas_msun"]
                    paired = data["paired"]
                    np.testing.assert_array_equal(paired, stored[cfg+"_paired"])
                other, = [k for k in CONFIGS if k!=cfg]
                weights, has = beam_weights(pts, flux, targets, beam(meta, other))
                has = has.reshape(SHAPE)
                for j, g in enumerate(groups):
                    if (g["galaxy"],g["origin"],g["map"]) != (gal,origin,cfg):
                        continue
                    np.testing.assert_array_equal(support[j], paired[INDEX].all(axis=(1,2)))
                    prefix = f'{cfg}_{g["mesh"]}_{g["ml"]}_'
                    for label, name in (("q","qumond"),("g","empirical")):
                        centre = stored[prefix+label+"_centre"]
                        for f, frame in enumerate(("raw","relative")):
                            rays = stored[prefix+label+"_rays"] + f*vector_offset(targets,centre)
                            emit = stored[prefix+label+"_emit"] + f*vector_offset(pts,centre)
                            if not (np.isfinite(emit).all() and np.isfinite(rays).all()):
                                raise ArithmeticError("Missing forces")
                            bad = (weights @ (emit<=0.).astype(float)).reshape(SHAPE)
                            data = values[j,f,models.index(name)]
                            for obs, ok in ((1,rays>0.),(2,(bad==0.) & has)):
                                np.testing.assert_array_equal(ok[INDEX].all(axis=(1,2,3)),
                                                              np.isfinite(data[obs]).all(axis=0))
                            for k,b,t in np.ndindex(SHAPE):
                                yield dict(galaxy=gal,origin=origin,map=cfg,mesh=g["mesh"],ml=g["ml"],
                                           frame=frame,model=name,radius_arcsec=int(RADII[k]),
                                           side=("positive","negative")[b],angle_deg=b*180+(t-5)*360/64,
                                           paired=bool(paired[k,t]),has_beam=bool(has[k,b,t]),
                                           g_ms2=float(rays[k,b,t]),nonpositive_light=float(bad[k,b,t]))
        print(gal,origin,flush=True)


def run(base,out):
    rows = list(analyze(base))
    table = list(summarize(rows))
    if len(rows)!=54912 or len(table)!=624:
        raise ValueError("Incomplete directional diagnosis")
    out.mkdir()
    write_csv(out/"sectors.csv",table)
    buf = io.StringIO()
    writer = csv.DictWriter(buf,fieldnames=rows[0].keys(),lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    (out/"angles.csv.gz").write_bytes(gzip.compress(buf.getvalue().encode(),mtime=0))


if __name__=="__main__":
    run(*map(Path,sys.argv[1:]))
