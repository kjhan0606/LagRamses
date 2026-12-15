"""New static fields at an intermediate stellar mass for fixed-score mock observations."""
import json
from pathlib import Path
import sys

import numpy as np

from mhongoose_odd import (CONFIGS, RADII, RAYS, OBJECTS, FOLDERS, input_fields, midplane,
                            path_to, radial, solve, write_csv)

GALAXIES = OBJECTS[:2]
ML, MESH = .6, 512


def generate(root, out):
    out.mkdir()
    audit = []
    for gal in GALAXIES:
        src = path_to(root, gal)
        meta = json.loads((src/"sources.json").read_text())[gal]
        radii = RADII * meta["kpc_arcsec"]
        a = RAYS*2*np.pi/64
        xy = radii[:, None, None]*np.stack([np.cos(a), np.sin(a)])[:, None, :, :]
        gf, sf, ok = input_fields(gal, FOLDERS[gal][1])
        for i, cfg in enumerate(CONFIGS):
            path = src/f"{gal}_{cfg}_p3.npz"
            with np.load(path) as z:
                points = z["gas_xy"]
                np.testing.assert_array_equal(z["paired"], ok[i])
                stars, gas = z["stars_msun"].sum()*ML/.5, z["gas_msun"].sum()
            data = dict(galaxy=gal, config=cfg, ml=ML, mesh=MESH, origin="p3")

            def capture(geometry, newton, qumond, baryons, prediction, cn, cq):
                for name, field, sampled, centre in (("g", newton, baryons, cn),
                                                      ("q", qumond, prediction, cq)):
                    plane = midplane(field, geometry)
                    rays = sampled[0][:, RAYS]
                    np.testing.assert_allclose(radial(plane, xy, 64.), rays, atol=1.e-23, rtol=1.e-10)
                    data[name+"_centre"] = centre
                    data[name+"_emit"] = radial(plane, points, 64.)
                diff = baryons[0][:, RAYS] - (gf[i] + ML/.5*sf[i])
                np.testing.assert_allclose(baryons[0][:, RAYS], gf[i]+ML/.5*sf[i],
                                           rtol=1.e-9, atol=1.e-23)
                data["max_error_ms2"] = float(np.abs(diff).max())

            raw, shifted = solve(path, radii, MESH, 1, ml=ML, capture=capture)
            if raw[0] != "raw" or shifted[0] != "relative":
                raise ValueError("Unexpected frame order")
            p = raw[1]
            np.testing.assert_allclose([p["stellar_msun"], p["gas_msun"]], [stars, gas], rtol=1.e-10)
            np.testing.assert_allclose(stars, meta["photometry"]["star_mass_msun"]*ML/.5)
            audit.append(dict(galaxy=gal, map=cfg, mesh=MESH, ml=ML, emitters=len(points.T),
                              max_error_ms2=data["max_error_ms2"], **p))
            np.savez_compressed(out/f"{gal}_{cfg}.npz", **data)
            print(gal, cfg, MESH, ML, flush=True)
    write_csv(out/"mass.csv", audit)


if __name__ == "__main__":
    generate(*map(Path, sys.argv[1:]))
