"""Pack matched NGC 1744 light models with one common gas map for lagRamses."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from ddo52_prepare_disc_map import (BOX_KPC, HELIUM_FACTOR, UNIT_DENSITY, UNIT_LENGTH_CM,
                                    sha256, write_map)
from ngc1744_disc import CONFIGS, DISTANCE_MPC, EDGES, INCLINATION_DEG, redistribute

KPC_PER_ARCSEC = DISTANCE_MPC*1000*np.deg2rad(1/3600)
LSUN_PER_MJY = (DISTANCE_MPC*1e5)**2/(1000*280.9*10**(-0.4*3.24))
SIZE = 512
PITCH = BOX_KPC/SIZE


def deposit(x, y, mass):
    """Cloud-in-cell at cell centres. No wrapping or edge loss."""
    if (x.shape != y.shape or x.shape != mass.shape or not np.isfinite([x,y,mass]).all()
            or np.any(mass < 0) or mass.sum() <= 0):
        raise ValueError("Invalid source samples")
    position = np.stack((x,y))/PITCH + SIZE/2 - .5
    base = np.floor(position).astype(int)
    if base.min() < 0 or base.max()+1 >= SIZE:
        raise ValueError("Source extends beyond the disc grid")
    fx, fy = position-base
    pixels = np.zeros((SIZE,SIZE))
    for i, wx in enumerate((1-fx,fx)):
        for j, wy in enumerate((1-fy,fy)):
            np.add.at(pixels,(base[1]+j,base[0]+i),mass*wx*wy)
    axis = (np.arange(SIZE)+.5-SIZE/2)*PITCH
    np.testing.assert_allclose(pixels.sum(), mass.sum(), rtol=1e-12)
    np.testing.assert_allclose([pixels.sum(0)@axis,pixels.sum(1)@axis],
                               [mass@x,mass@y], atol=1e-12*mass.sum(),rtol=1e-12)
    return pixels


def centroid_audit(x, y, signed, positive, edges, origin=(0.,0.)):
    """Measure the first moment changed by positivity in each native ring."""
    xy = np.asarray([x,y], dtype=float)
    signed, positive = np.asarray(signed,float), np.asarray(positive,float)
    if (xy.shape != (2,signed.size) or signed.ndim != 1 or positive.shape != signed.shape
            or not np.isfinite(xy).all() or not np.isfinite(positive).all()
            or np.any(positive < 0) or not 0 < signed.sum() < np.inf):
        raise ValueError("Invalid centroid samples")
    radius = np.hypot(*xy)
    expected, _, _ = redistribute(radius,signed,edges)
    np.testing.assert_allclose(positive,expected,rtol=1e-11,atol=0)
    # Normalize each contribution by the whole disc, even in zero-net rings.
    bins = np.searchsorted(edges,radius,side="right")-1
    delta = (positive-signed)/signed.sum()
    rings = np.column_stack([np.bincount(bins,weights=v*delta,minlength=len(edges)-1) for v in xy])
    change = rings.sum(axis=0)
    before = xy@signed/signed.sum()+origin
    after = xy@positive/positive.sum()+origin
    np.testing.assert_allclose(after-before,change,atol=1e-9,rtol=1e-11)
    return dict(signed_disc_arcsec=before.tolist(), resolved_disc_arcsec=after.tolist(),
                shift_disc_arcsec=change.tolist(), ring_edges_arcsec=edges.tolist(),
                ring_contributions_disc_arcsec=rings.tolist())


def sky_shift(geometry, sigma):
    """One common sky offset, in MJy/sr and mJy per original IRAC pixel."""
    rms = float(geometry["large_scale_sky_rms_MJy_sr"])
    matrix = np.asarray(geometry["pixel_to_east_north_arcsec"], dtype=float)
    if matrix.shape != (2,2) or not np.isfinite(matrix).all():
        raise ValueError("Invalid IRAC geometry")
    area = abs(np.linalg.det(matrix))
    if sigma not in (-1,0,1) or not np.isfinite([area,rms]).all() or min(area,rms) <= 0:
        raise ValueError("Invalid sky perturbation")
    return sigma*rms, sigma*rms*area*1e9*np.deg2rad(1/3600)**2


def stars(light, fill, aligned, factor, pixel_shift=0., origin_override=None):
    x, y = light["major_arcsec"], light["minor_arcsec"]
    radius = np.hypot(x,y)
    edges = np.arange(0,209,4)
    # Both mask fills reproduce constants. Shift before enforcing positivity.
    signed = light[fill]-pixel_shift
    flux, total, scale = redistribute(radius,signed,edges)
    circular = light[fill+"_circular"]-pixel_shift
    np.testing.assert_allclose(np.histogram(radius,edges,weights=circular)[0],total,atol=1e-9)
    dx, dy = (0.,0.) if aligned else light["origin_in_hi_disc_arcsec"]
    if origin_override is not None:
        if aligned or np.shape(origin_override)!=(2,) or not np.isfinite(origin_override).all():
            raise ValueError("Require one finite disc position without alignment")
        dx,dy = map(float,origin_override)
    grids = {name: deposit((x+dx)*KPC_PER_ARCSEC,(y+dy)*KPC_PER_ARCSEC,values*factor)
             for name,values in (("resolved",flux),("circular",circular))}
    audit = centroid_audit(x,y,signed,flux,edges,(dx,dy))
    return grids, dict(stellar_centroid=audit, origin_arcsec=[dx,dy], positive_rescale=scale.tolist(),
                       negative_mJy=float(-np.minimum(signed,0).sum()))


def prepare(args):
    star = args.light/f"{args.centre}_light.npz"
    gas = args.gas/f"{args.config}.npz"
    phot = args.light/"apertures.csv"
    with phot.open(newline="") as f:
        row, = [r for r in csv.DictReader(f) if float(r["aperture_semimajor_arcsec"]) == args.aperture]
    inputs = [star,gas,phot]
    # Preserve the same fine tracer even when only the gravity source changes.
    normalization = getattr(args,"mass_from",None) or args.config
    if normalization not in CONFIGS:
        raise ValueError("Unknown gas normalization")
    for name in sorted({"r00_t00",normalization}-{args.config}):
        inputs.append(args.gas/f"{name}.npz")
    sigma = args.sky_sigma
    delta = pixel_shift = 0.
    restored = float(row["area_restored_mJy"])
    if sigma:
        geometry = args.light/"geometry.json"
        inputs.append(geometry)
        delta, pixel_shift = sky_shift(json.loads(geometry.read_text()),sigma)
        # Hold the catalogue target fixed, remeasure the aperture denominator.
        restored -= delta*float(row["sky_response_mJy_per_MJy_sr"])
    if not np.isfinite(restored) or restored <= 0:
        raise ValueError("Nonpositive sky-adjusted aperture")
    correction = float(row["p3_corrected_mJy"])/restored
    if not np.isfinite([correction,args.ml]).all() or min(correction,args.ml) <= 0:
        raise ValueError("Invalid stellar normalization")
    factor = correction*args.ml*LSUN_PER_MJY
    star_norm = getattr(args,"stellar_mass_from",None) or args.centre
    if star_norm not in ("HI","P3"):
        raise ValueError("Unknown stellar mass reference")
    with np.load(star) as light:
        override = getattr(args,"origin_override",None)
        grids, info = stars(light,args.fill,args.aligned,factor,pixel_shift,override)
        if override is not None:
            info["native_origin_arcsec"] = light["origin_in_hi_disc_arcsec"].tolist()
    native_star = float(grids["resolved"].sum())
    target_star = native_star
    if star_norm != args.centre:
        # Match the complete truncated disc, using the same sky, fill and calibration.
        reference = args.light/f"{star_norm}_light.npz"
        inputs.append(reference)
        with np.load(reference) as light:
            ref_grids, _ = stars(light,args.fill,False,factor,pixel_shift)
        target_star = float(ref_grids["resolved"].sum())
    for grid in grids.values():
        grid *= target_star/native_star
        np.testing.assert_allclose(grid.sum(),target_star,rtol=1e-11,atol=0.)
    with np.load(gas) as hi:
        if float(hi["distance_mpc"]) != DISTANCE_MPC:
            raise ValueError("Gas distance mismatch")
        gas_audit = centroid_audit(hi["major_arcsec"],hi["minor_arcsec"],hi["signed_hi_msun"],hi["hi_msun"],EDGES)
        g = deposit(hi["major_arcsec"]*KPC_PER_ARCSEC,hi["minor_arcsec"]*KPC_PER_ARCSEC,
                    hi["hi_msun"]*HELIUM_FACTOR)
        np.testing.assert_allclose(g.sum(),hi["annular_hi_msun"].sum()*HELIUM_FACTOR,rtol=1e-11)
    native = float(g.sum())
    target = native
    if normalization != args.config:
        with np.load(args.gas/f"{normalization}.npz") as ref:
            masses = ref["hi_msun"]
            if (float(ref["distance_mpc"]) != DISTANCE_MPC or not np.isfinite(masses).all()
                    or np.any(masses < 0) or not 0 < masses.sum() < np.inf):
                raise ValueError("Invalid reference gas mass or distance")
            np.testing.assert_allclose(masses.sum(),ref["annular_hi_msun"].sum(),rtol=1e-11)
            target = float(masses.sum()*HELIUM_FACTOR)
        # Change the gravity source before both solves. Keep the tracer untouched.
        g *= target/native
        np.testing.assert_allclose(g.sum(),target,rtol=1e-12)
    relative = {}
    for label in ("signed","resolved","shift"):
        key = label+"_disc_arcsec"
        vector = np.subtract(info["stellar_centroid"][key],gas_audit[key])
        relative[key] = vector.tolist()
        relative[label+"_sky_arcsec"] = float(np.hypot(vector[0],vector[1]*np.cos(np.deg2rad(INCLINATION_DEG))))
    args.output.mkdir()
    report = dict(gas_centroid=gas_audit, stellar_minus_gas=relative,
                  centre=args.centre, aligned=args.aligned, fill=args.fill, config=args.config,
                  ml=args.ml, aperture_arcsec=args.aperture, flux_factor=correction,
                  luminosity_per_mJy=LSUN_PER_MJY, helium_factor=HELIUM_FACTOR, distance_mpc=DISTANCE_MPC,
                  star_cutoff_arcsec=208, stellar_mass_msun=target_star,
                  stellar_mass_centre=star_norm, native_stellar_msun=native_star,
                  stellar_scale=target_star/native_star,
                  mass_config=normalization, native_gas_msun=native, gas_scale=target/native,
                  gas_mass_msun=float(g.sum()), box_kpc=BOX_KPC, pitch_kpc=PITCH, size=SIZE,
                  unit_density=UNIT_DENSITY, unit_length_cm=UNIT_LENGTH_CM,
                  sky_sigma=sigma, sky_shift_MJy_sr=delta, sky_subtracted_mJy_per_pixel=pixel_shift,
                  adjusted_aperture_mJy=restored, fixed_p3_target_mJy=float(row["p3_corrected_mJy"]),
                  inputs={p.name:sha256(p) for p in inputs}, packed={}, **info)
    for name,grid in grids.items():
        path = args.output/f"{name}_disc_map_code.dat.gz"
        report["packed"][name] = write_map(path,grid,g,size=SIZE,pitch=PITCH)
    with (args.output/"sources.json").open("x") as f:
        json.dump(report,f,allow_nan=False,indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("light","gas","output"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--centre",choices=["HI","P3"],required=True)
    parser.add_argument("--stellar-mass-from",choices=["HI","P3"],
                        help="Match the stellar mass within 208 arcsec of the selected reference centre")
    parser.add_argument("--aligned",action="store_true")
    parser.add_argument("--fill",choices=["harmonic","mean"],required=True)
    parser.add_argument("--config",choices=CONFIGS,required=True)
    parser.add_argument("--mass-from",choices=CONFIGS,
                        help="Use the total gas mass from this map while preserving the selected morphology")
    parser.add_argument("--ml",type=float,required=True)
    parser.add_argument("--aperture",type=float,choices=[69.2,130.9,199.5,216.],default=199.5)
    parser.add_argument("--sky-sigma",type=int,choices=(-1,0,1),default=0,
                        help="Shift sky subtraction by a common RMS multiple at fixed P3 aperture flux")
    prepare(parser.parse_args())
