"""Inject displaced apertures into static fields at unseen stellar and halo parameters."""
import csv
import gzip
import io
import json
from pathlib import Path
import sys

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
import numpy as np
from scipy.spatial.distance import cdist
from scipy.special import ndtr

from eso_pair_sources import TARGETS, axes, positions, read_image
from mhongoose_midmass import ML, MESH, GALAXIES, path_to
from mhongoose_projection import (CONFIGS, DIRECTIONS, INDEX, RADII, SHAPE, M_PER_KPC,
                                  beam, beam_weights, dc14_dm_v2, dm_v2, empirical_rar,
                                  halo_parameters, los_speed, vector_offset, write_csv)
from mhongoose_stream import basis
from mhongoose_transfer import operator

SIGMA = np.array([.25, .5, 1., 2.])
PKEYS = ("p025", "p050", "p100", "p200")
REPS = 4096
STEPS = (.25, .5, 1., 2., 4.)
CONTROL = ("nfw", "halo", "joint")


def geometry(meta, gal):
    phot = meta["photometry"]
    origin = SkyCoord(phot["p3_ra_deg"], phot["p3_dec_deg"], unit="deg")
    ra, dec = ("22h57m20.23s", "-41d04m28.1s") if gal == "NGC7424" else TARGETS[gal][:2]
    kin = SkyCoord(ra, dec)
    np.testing.assert_allclose(origin.separation(kin).arcsec, meta["offset_arcsec"], atol=1.e-7)
    yield "fixed", 0., 0., origin
    for distance in STEPS:
        for pa in range(0, 360, 45):
            yield "offset", distance, pa, origin.directional_offset_by(pa*u.deg, distance*u.arcsec)
    yield "published", meta["offset_arcsec"], origin.position_angle(kin).deg, kin


def apertures(root, meta, gal, cfg):
    directory = root/gal.lower().replace("-", "-g")
    mask, hdr = read_image(directory/f"{cfg}_mask-2d.fits")
    intensity, hdr2 = read_image(directory/f"{cfg}_mom0_pb.fits")
    wcs = WCS(hdr).celestial
    if not wcs.wcs.compare(WCS(hdr2).celestial.wcs) or intensity.shape != mask.shape:
        raise ValueError("Incompatible mask")
    support = (mask == meta["radio"][cfg]["source_mask_label"]) & (intensity > 0) & np.isfinite(intensity)
    rotation = axes(meta["inc_deg"], meta["pa_deg"])
    xy = RADII[:, None, None, None]*DIRECTIONS[None]
    east, north = (xy.reshape(-1, 2) @ np.linalg.inv(rotation).T).T
    locations = list(geometry(meta, gal))
    for name, distance, pa, centre in locations:
        sky = SkyCoord(east*u.arcsec, north*u.arcsec, frame=centre.skyoffset_frame()).icrs
        pts = positions(sky, locations[0][-1], rotation).T.reshape(*SHAPE, 2)
        if name == "fixed":
            np.testing.assert_allclose(pts, xy, atol=1.e-6)
        y, x = wcs.world_to_array_index(sky)
        valid = (x >= 0) & (x < mask.shape[1]) & (y >= 0) & (y < mask.shape[0])
        ok = np.zeros_like(valid)
        ok[valid] = support[y[valid], x[valid]]
        yield name, distance, pa, pts*meta["kpc_arcsec"], ok.reshape(SHAPE)


def models(meta, xy, field):
    radius = np.linalg.norm(xy, axis=1)
    mass = meta["photometry"]["star_mass_msun"]*ML/.5
    projection = np.sin(np.deg2rad(meta["inc_deg"]))*xy[:, 0]/radius
    if np.any(radius <= 0):
        raise ValueError("Undefined velocity at origin")
    halos = []
    for ds, dc in [(0., 0.), *[(s, c) for s in (-.075, .075) for c in (-.055, .055)]]:
        params = halo_parameters(mass, ds, dc)
        v2, info = dc14_dm_v2(radius, mass, *params)
        rv = info["dc14_r92p8c_kpc"]
        suffix = f"{ds:+.3f}_{dc:+.3f}"
        coeff = 1.e6/(radius*M_PER_KPC)
        halos.append(("nfw_"+suffix, dm_v2(radius, *params)*coeff, None))
        halos.append(("dc14_"+suffix, v2*coeff, (radius <= .01*rv) | (radius >= rv)))
    for relative, frame in enumerate(("raw", "relative")):
        g, q = [field[p+"_emit"] + relative*vector_offset(xy, field[p+"_centre"]) for p in ("g", "q")]
        yield frame, "qumond", los_speed(q, radius, projection), None
        local = empirical_rar(np.where(g > 0., g, np.nan))
        yield frame, "empirical", los_speed(local, radius, projection), None
        for key, extra, outside in halos:
            yield frame, key, los_speed(g+extra, radius, projection), outside
    yield "none", "smooth", 80.*projection*radius/np.sqrt(radius**2+4.), None


def accepted(control, model):
    if control == "joint" or model == "qumond":
        return True
    if control == "halo":
        return model.startswith(("nfw_", "dc14_"))
    return model == "nfw_+0.000_+0.000"


def decision(fit):
    rings = np.asarray(fit["ring_sum_weights"])
    np.testing.assert_allclose(np.asarray(fit["triplet_weights"]) @ operator()[fit["basis_indices"]],
                               rings, atol=1.e-12)
    used = np.zeros(len(RADII), bool)
    used[INDEX[np.array(fit["retained"]) % 9].ravel()] = True
    if (abs(rings.sum()) > 1.e-10 or 2*np.abs(rings).sum() > 1.+1.e-9
            or np.any(np.abs(rings[~used]) > 1.e-12)):
        raise ArithmeticError("Invalid weights")
    return np.repeat(rings/11, 22), np.repeat(used, 22)


def response(pts, cov, weights):
    coords = pts.reshape(-1, 2) @ np.linalg.inv(np.linalg.cholesky(cov)).T
    corr = np.exp(-cdist(coords, coords, metric="sqeuclidean")/4)
    return float(np.sqrt(weights @ corr @ weights))


def draw(gap, sigma, vector, rng):
    """Sample the exact scalar projection of a Gaussian field and random streaming."""
    if not np.isfinite([gap, sigma]).all() or sigma <= 0:
        raise ValueError("Invalid score or covariance")
    prob = ndtr(gap/(sigma*SIGMA))
    noise = sigma*rng.standard_normal(REPS)
    phase = rng.uniform(0, 2*np.pi, (REPS, 6))
    shift = 2.*(np.cos(phase) @ vector[::2] + np.sin(phase) @ vector[1::2])
    count = int(np.count_nonzero(gap+noise > 0))
    mixed = int(np.count_nonzero(gap+noise+shift > 0))
    if abs(count-REPS*prob[2]) > 7*np.sqrt(REPS*prob[2]*(1.-prob[2]))+8:
        raise ArithmeticError("Mock and analytic Gaussian probabilities disagree")
    return dict(zip(PKEYS, prob), correct=count, streaming_correct=mixed)

def experiment(base, fields, images, gal, cfg, rng):
    src = path_to(base, gal)
    meta = json.loads((src/"sources.json").read_text())[gal]
    frozen = base/"mhongoose_transfer_1752407/products/weights.json"
    fits = {r["control"]: r["fit"] for r in json.loads(frozen.read_text())
            if (r["galaxy"], r["origin"], r["frame"], r["statistic"]) == (gal, "p3", "both", "joint")}
    if set(fits) != set(CONTROL):
        raise ValueError("Incomplete scores")
    with np.load(src/f"{gal}_{cfg}_p3.npz") as f:
        xy, flux, p3 = f["gas_xy"].T, f["gas_msun"], f["paired"]
    with np.load(src/f"{gal}_{cfg}_kin.npz") as f:
        kin = f["paired"]
    with np.load(fields/f"{gal}_{cfg}.npz") as f:
        if (str(f["galaxy"]), str(f["config"]), str(f["origin"]), float(f["ml"]), int(f["mesh"])) != (
                gal, cfg, "p3", ML, MESH):
            raise ValueError("Unexpected field")
        cases = list(models(meta, xy, dict(f)))
    if len(cases) != 25:
        raise ValueError("Expected two frames and one smooth control")
    speeds = np.column_stack([v for _, _, v, _ in cases])
    bad = ~np.isfinite(speeds)
    speeds[bad] = 0.
    outside = {name: mask for _, name, _, mask in cases if mask is not None}
    labels = list(outside)
    mask = np.column_stack(list(outside.values())).astype(float)
    streaming = basis(xy/meta["kpc_arcsec"], meta["inc_deg"]).reshape(len(xy), -1)
    other, = [c for c in CONFIGS if c != cfg]
    kernel = beam(meta, other)
    common = kernel+beam(meta, cfg)
    for mode, d, pa, pts, ok in apertures(images, meta, gal, cfg):
        if mode != "offset":
            np.testing.assert_array_equal(ok.all(axis=1), p3 if mode == "fixed" else kin)
        weights, support = beam_weights(xy, flux, pts, kernel)
        mixed = weights @ speeds
        invalid = weights @ bad > 0
        outside_frac = weights @ mask
        streamed = weights @ streaming
        for control in CONTROL:
            fit = fits[control]
            w, used = decision(fit)
            sigma = response(pts, common, w)
            np.testing.assert_allclose(sigma, fit["sigma_per_unit_kms"], rtol=1.e-5)
            covered = np.all((ok.ravel() & support)[used])
            predicted = w @ mixed
            effect = w @ streamed
            for j, (frame, model, _, _) in enumerate(cases):
                if not accepted(control, model):
                    continue
                status = ("no_tracer" if not covered else "invalid_force" if invalid[used, j].any()
                          else "valid")
                side = 1 if model == "qumond" else -1
                row = dict(galaxy=gal, control=control, map=cfg, frame=frame, model=model, mode=mode,
                           offset=d, pa=pa, status=status, unit_noise=sigma, max_outside=None,
                           weighted_outside=None, gap=None, p025=None, p050=None, p100=None, p200=None,
                           correct=None, streaming_correct=None)
                if covered and model in outside:
                    frac = outside_frac[:, labels.index(model)]
                    row.update(max_outside=frac[used].max(), weighted_outside=np.abs(w)@frac/np.abs(w).sum())
                if status == "valid":
                    gap = float(side*(predicted[j]-fit["qumond_above_kms"]))
                    row.update(gap=gap, **draw(gap, sigma, side*effect, rng))
                yield row
    print(gal, cfg, flush=True)


def aggregate(rows):
    groups = {}
    for row in rows:
        key = tuple(row[k] for k in ("galaxy", "control", "mode", "offset"))
        groups.setdefault(key, []).append(row)
    for (gal, control, mode, d), group in groups.items():
        expected = (8 if mode == "offset" else 1)*2*dict(nfw=4, halo=22, joint=25)[control]
        if len(group) != expected:
            raise ValueError("Incomplete directions or scenarios")
        valid = [r for r in group if r["status"] == "valid"]
        extrapolate = [r for r in valid if r["max_outside"] is not None]
        record = dict(galaxy=gal, control=control, mode=mode, offset=d, total=len(group),
                      no_tracer=sum(r["status"] == "no_tracer" for r in group),
                      invalid_force=sum(r["status"] == "invalid_force" for r in group),
                      valid=len(valid), wrong=sum(r["gap"] <= 0 for r in valid),
                      all_correct=len(valid) == len(group) and all(r["gap"] > 0 for r in valid),
                      max_outside=max((r["max_outside"] for r in extrapolate), default=None),
                      weighted_outside=max((r["weighted_outside"] for r in extrapolate), default=None))
        for key, flag in (("q", True), ("h", False)):
            subset = [r for r in valid if (r["model"] == "qumond") == flag]
            for metric in ("gap", *PKEYS, "streaming_correct"):
                value = min((r[metric] for r in subset), default=None)
                if metric == "streaming_correct" and value is not None:
                    value /= REPS
                record[f"{key}_{metric}"] = value
            worst = min(subset, key=lambda r:r["gap"], default=None)
            for k in ("map", "frame", "model", "pa"):
                record[f"{key}_{k}"] = worst[k] if worst else None
        yield record


def run(base, fields, images, out):
    rng = np.random.default_rng(20261215)
    rows = [r for gal in GALAXIES for cfg in CONFIGS for r in experiment(base, fields, images, gal, cfg, rng)]
    summary = list(aggregate(rows))
    if len(summary) != 42 or len(rows) != 8568:
        raise ValueError("Incomplete experiment")
    out.mkdir()
    write_csv(out/"summary.csv", summary)
    buffer = io.StringIO()
    writer = csv.DictWriter(buffer, fieldnames=rows[0].keys(), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    (out/"trials.csv.gz").write_bytes(gzip.compress(buffer.getvalue().encode(), mtime=0))


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
