"""Form common DDO 133 inputs for two gravity laws without a velocity file."""
import json
from pathlib import Path
import sys

from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
import numpy as np

from ddo133_light import growth, photometry, read_image, write_csv
from ddo133_baryon_inputs import (CENTER, DISTANCE_MPC, INCLINATION_DEG, POSITION_ANGLES_DEG,
                                 IRAC_SOLAR_FLUX_AT_10PC_JY, MAP_NAMES)
from ddo154_hi_annuli import HI_MASS_PER_FLUX
from ddo154_hi_force import HELIUM_FACTOR
from eso_pair_sources import RAYS, axes, balanced, positions
from ngc1744_source import deposit, PITCH, SIZE
from sparc_feature_power import sha256

ROOT = Path(__file__).resolve().parents[1] / "results"
PARENT = ROOT / "ddo133_baryons_1674140"
LIGHT = ROOT / "ddo133_light_1753075/products"
RADII = np.arange(11., 166., 11.)
KPC = DISTANCE_MPC*1.e3*np.deg2rad(1./3600.)
PER_MJY = .5*(DISTANCE_MPC*1.e5)**2/(1000*IRAC_SOLAR_FLUX_AT_10PC_JY)
STEP = PITCH/2
CENTRES = ("p3", "iorio")
CASES = tuple((origin, angle) for origin in CENTRES for angle in POSITION_ANGLES_DEG)
GASES = ("natural", "robust")
LIGHTS = ("cut", "extended")


def register(xy, mass):
    """Use the existing cell-centred CIC routine at a physical pitch of STEP."""
    grid = deposit(*(xy*KPC*(PITCH/STEP)), mass)
    axis = (np.arange(SIZE)+.5-SIZE/2)*STEP
    np.testing.assert_allclose([grid.sum(0)@axis, grid.sum(1)@axis],
                               (xy*KPC)@mass, atol=1.e-11*mass.sum(), rtol=1.e-11)
    return grid


def shell_weights(r, edges, samples, target):
    bins = np.searchsorted(edges, r, side="right")-1
    if (np.min(bins)<0 or np.max(bins)>=len(target) or not np.all(target>0)
            or not np.isfinite(samples).all() or not np.isfinite(target).all()):
        raise ValueError("Invalid shell selection or weights")
    total = np.bincount(bins, weights=samples, minlength=len(target))
    if np.min(total)<=0:
        raise ValueError("A shell has zero or negative integrated signal")
    out = np.maximum(0., samples)
    keep = np.bincount(bins, weights=out, minlength=len(target))
    out *= (target/keep)[bins]
    np.testing.assert_allclose(np.bincount(bins, weights=out), target, rtol=1.e-9)
    return out


def stellar(p):
    table = np.genfromtxt(PARENT/"ddo133_stellar_annuli.csv", names=True, delimiter=",")
    np.testing.assert_array_equal(table["sample_radius_arcsec"], RADII)
    edges = np.r_[0., table["outer_arcsec"]]
    np.testing.assert_array_equal(edges[1:], RADII+5.5)
    cumulative = table["shell_mJy"].cumsum()
    np.testing.assert_allclose(cumulative, [growth(p,a)[1] for a in edges[1:]])
    y, x = np.nonzero(p["radii"] < edges[-1])
    r = p["radii"][y, x]
    samples = p["image"][y,x].astype(float)
    ok = (p["mask"][y,x] == 0) & np.isfinite(samples) & (samples != 0)
    samples -= float(p["row"]["sky1"])
    idx = np.floor(r/2.).astype(int)
    counts = np.bincount(idx[ok], minlength=idx.max()+1)
    if np.any(counts == 0):
        raise ValueError("Missing background samples")
    means = np.bincount(idx[ok], weights=samples[ok])/counts
    flux = np.where(ok, samples, means[idx])*p["factor"]
    restored = np.genfromtxt(LIGHT/"photometry.csv", names=True, delimiter=",")
    np.testing.assert_allclose(flux.sum(), restored["area_restored_mJy"][restored["radius"]==edges[-1]],
                               rtol=1.e-8)
    inner = shell_weights(r, edges, flux, table["shell_mJy"])
    outer_edges = np.array([edges[-1], 220., 300., p["profile"][-1,-1]])
    extra = np.diff([growth(p,a)[1] for a in outer_edges])
    oy, ox = np.nonzero((p["radii"] >= edges[-1]) & (p["radii"] < outer_edges[-1]))
    rr = p["radii"][oy,ox]
    tail = shell_weights(rr, outer_edges, np.ones_like(rr), extra)
    np.testing.assert_allclose(inner.sum()+tail.sum(), growth(p, outer_edges[-1])[1], rtol=1.e-10)
    return ((p["wcs"].pixel_to_world(x, y), inner*PER_MJY),
            (p["wcs"].pixel_to_world(ox, oy), tail*PER_MJY))


def radio(data, key):
    file = data / MAP_NAMES[GASES.index(key)]
    meta, = [r for r in json.loads((PARENT/"ddo133_maps.json").read_text())["maps"]
             if r["file"] == file.name and r["position_angle_deg"] == 0]
    image, hdr = read_image(file)
    if (hdr["BUNIT"].strip() != "JY/B*M/S" or sha256(file) != meta["sha256"]
            or np.isinf(image).any()):
        raise ValueError("Unknown H I units or reduction")
    w = WCS(hdr).celestial
    area = abs(np.linalg.det(w.pixel_scale_matrix))*3600**2
    beam_area = np.pi*np.prod(meta["beam_arcsec"])/(4*np.log(2))
    y, x = np.nonzero(np.isfinite(image) & (image != 0))
    hi = image[y,x].astype(float)*area/(1000*beam_area)*HI_MASS_PER_FLUX*DISTANCE_MPC**2
    np.testing.assert_allclose(hi.sum(), meta["signed_hi_mass_msun"], rtol=1.e-11)
    return w.pixel_to_world(x,y), hi*HELIUM_FACTOR, w, image > 0


def support(wcs, positive, origin, rot):
    a = RAYS*2*np.pi/64.
    rays = RADII[:,None,None,None]*np.stack((np.cos(a), np.sin(a)), axis=-1)
    e,n = np.linalg.solve(rot, rays.reshape(-1, 2).T)
    world = SkyCoord(e*u.arcsec, n*u.arcsec, frame=origin.skyoffset_frame()).icrs
    x, y = np.rint(wcs.world_to_pixel(world)).astype(int)
    if min(x.min(), y.min()) < 0 or x.max()>=positive.shape[1] or y.max()>=positive.shape[0]:
        raise ValueError("Ray leaves the released image")
    return positive[y,x].reshape(15,2,11).all(axis=1)


def run(data, out):
    p = photometry(data/"s4g")
    inner, outer = stellar(p)
    inputs = {key: radio(data, key) for key in GASES}
    out.mkdir()
    rows, coverage = [], []
    for origin, angle in CASES:
        pos = p["p3"] if origin=="p3" else CENTER
        rot = axes(INCLINATION_DEG, angle)
        key = dict(origin=origin, pa_deg=angle)
        def place(stars):
            sky, mass = stars
            return register(positions(sky,pos,rot),mass)
        cut = place(inner)
        extended = cut+place(outer)
        fields = dict(cut=cut, extended=extended, radii_arcsec=RADII)
        for gas, (sky, mass, wcs, positive) in inputs.items():
            xy = positions(sky,pos,rot)
            r = np.hypot(*xy)
            boundaries = np.r_[0., np.arange(16.5, r.max()+11.01, 11.)]
            m, audit = balanced(r,mass,boundaries)
            fields[gas] = register(xy,m)
            paired = support(wcs, positive, pos, rot)
            fields[gas+"_pairs"] = paired
            rows.append(dict(**key, gas=gas, cut_msun=cut.sum(), extended_msun=extended.sum(),
                             gas_msun=m.sum(), gas_negative_fraction=audit["removed_negative_fraction"],
                             gas_peak_coordinate_kpc=KPC*np.max(np.abs(xy)),
                             gas_merged_edges=len(boundaries)-len(audit["edges_arcsec"])))
            for radius, rays in zip(RADII, paired, strict=True):
                coverage.append(dict(**key, gas=gas, radius_arcsec=radius, supported_pairs=rays.sum()))
        np.savez_compressed(out/f"{origin}_{angle}.npz", **fields)
    write_csv(out/"masses.csv", rows)
    write_csv(out/"pairs.csv", coverage)


if __name__=="__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
