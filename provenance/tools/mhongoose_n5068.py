"""A blind extension to NGC 5068 with fixed centres and two single-plane approximations."""
import csv
import json
from pathlib import Path
import sys

from astropy import units as u
from astropy.coordinates import SkyCoord
import numpy as np

from eso_pair_sources import (CONFIGS, RADII, RAYS, axes, stars, hi_map, balanced, positions, tracer,
                              HELIUM_FACTOR, HI_MASS_PER_FLUX, write_csv)
from mhongoose_centres import coordinates

REGISTER = Path(__file__).resolve().parents[1]/"results/mhongoose_centres"
PLANES = {"inner": (35.7, 342.4), "outer": (53., 224.)}
ORIGINS = ("p3", "optical", "ring")
SCALE = 5200*np.deg2rad(1./3600)
CENTRES = {"optical": ("13h18m54.5s", "-21d02m17s"), "ring": ("13h18m56.31s", "-21d02m41.8s")}


def read(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def aliases(data):
    cat = read(data/"s4g_centres_20261215.csv")
    if len(cat)!=2352:
        raise ValueError("Truncated S4G coordinate list")
    coords = SkyCoord([float(v["ra"]) for v in cat], [float(v["dec"]) for v in cat], unit="deg")
    named = {r["object"] for r in read(REGISTER/"named.csv")}
    sources = read(REGISTER/"geometry.csv")
    if len(sources)!=16:
        raise ValueError("Missing survey rows")
    for row in sources:
        sep = coordinates(row, "survey").separation(coords).arcsec
        indices = np.argsort(sep)
        close = indices[sep[indices]<=120]
        match = cat[indices[0]]["object"]
        yield dict(galaxy=row["galaxy"], nearest=match, distance_arcsec=sep[indices[0]],
                   matches=len(close), all_matches=" ".join(cat[i]["object"] for i in close),
                   in_named=bool(len(close) and match in named), excluded=row["excluded_deg"])


def flags(east, north):
    """Table 3 references sky PA, not deprojected azimuth."""
    if np.any(np.hypot(east, north) < 1.e-8):
        raise ValueError("Undefined direction at sector origin")
    theta = (np.rad2deg(np.arctan2(east,north))-224.) % 360
    signed = np.stack((theta, (-theta)%360))
    return theta, (signed>=30.) & (signed<=120.)


def footprint(origin, centre, rotation):
    a = RAYS*2*np.pi/64
    disc = RADII[:,None,None,None]*np.stack((np.cos(a),np.sin(a)),axis=-1)
    e,n = (disc.reshape(-1,2) @ np.linalg.inv(rotation).T).T
    sky = SkyCoord(e*u.arcsec, n*u.arcsec, frame=origin.skyoffset_frame()).icrs
    delta = sky.transform_to(centre.skyoffset_frame())
    theta,bad = flags(delta.lon.wrap_at(180*u.deg).arcsec, delta.lat.arcsec)
    return theta.reshape(13,2,11), bad.reshape(2,13,2,11)


def build(data, out):
    out.mkdir()
    write_csv(out/"aliases.csv", list(aliases(data)))
    folder = data/"ngc5068"
    row, = [r for r in read(REGISTER/"named.csv") if r["object"]=="NGC5068"]
    p3, light, sm, phot = stars(folder, row, 5.2)
    origins = {"p3": p3, **{k: SkyCoord(*v, frame="icrs") for k,v in CENTRES.items()}}
    pos = {k:dict(ra_deg=p.ra.deg,dec_deg=p.dec.deg,from_p3_arcsec=p3.separation(p).arcsec)
           for k,p in origins.items()}
    metadata = dict(distance_mpc=5.2, kpc_arcsec=SCALE, centres=pos, photometry=phot,
                    orientations=PLANES, radio={})
    coverage, triples = [], []
    for cfg in CONFIGS:
        sky, flux, radio, wcs, mask = hi_map(folder,cfg,origins,5.2)
        metadata["radio"][cfg] = radio
        for plane, angles in PLANES.items():
            rot = axes(*angles)
            for tag, origin in origins.items():
                xy = positions(sky, origin, rot)
                r = np.linalg.norm(xy, axis=0)
                gm, audit = balanced(r, flux, np.arange(0,16*(int(r.max()/16)+2),16.))
                gm *= HI_MASS_PER_FLUX*5.2**2*HELIUM_FACTOR
                np.testing.assert_allclose(gm.sum(), radio["total_detected_hi_mass_msun"]*HELIUM_FACTOR)
                if not np.isfinite(sm).all() or sm.sum()<=0 or not np.isfinite(gm).all():
                    raise ValueError("Invalid component mass")
                stars_xy = positions(light, origin, rot)*SCALE
                paired = tracer(wcs,mask,origin,rot)
                theta, veto = footprint(origin, origins["ring"], rot)
                rejected = veto.any(axis=2)
                safe = paired & ~rejected.any(axis=0)
                source = f"{plane}_{tag}_{cfg}"
                np.savez_compressed(out/(source+".npz"), gas_xy=xy*SCALE, gas_msun=gm,
                                    stars_xy=stars_xy, stars_msun=sm, paired=paired, safe=safe,
                                    sector_deg=theta, veto=veto)
                cfgs = dict(plane=plane, origin=tag, map=cfg)
                rows = []
                for j in range(9):
                    use = np.arange(j,j+5,2)
                    rows.append(dict(**cfgs, middle_arcsec=int(RADII[j+2]),
                                     covered=paired[use].all(),
                                     clean_forward=(paired[use]&~rejected[0,use]).all(),
                                     clean_reverse=(paired[use]&~rejected[1,use]).all(),
                                     clean=safe[use].all()))
                triples.extend(rows)
                counts = {k:sum(r[k] for r in rows) for k in ("covered","clean_forward","clean_reverse","clean")}
                coverage.append(dict(**cfgs, **counts, stars_msun=sm.sum(), gas_msun=gm.sum(),
                                     gas_extent_kpc=np.abs(xy*SCALE).max(), star_extent_kpc=np.abs(stars_xy).max(),
                                     negative_fraction=audit["removed_negative_fraction"]))
                print(source,counts,flush=True)
    write_csv(out/"coverage.csv",coverage)
    write_csv(out/"triplets.csv",triples)
    (out/"geometry.json").write_text(json.dumps(metadata,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    build(*map(Path,sys.argv[1:]))
