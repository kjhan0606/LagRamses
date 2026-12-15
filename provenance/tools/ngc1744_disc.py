"""NGC 1744 angular coordinates and signed vs nonnegative disc sources."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from astropy.coordinates import SkyCoord

from eso444_mhongoose_hi import CONFIGS, HI_MASS_PER_FLUX, load_maps

CENTRE = ("04h59m58.84s", "-26d01m34.0s")
DISTANCE_MPC = 9.3
EDGES = np.arange(0,641,16)
INCLINATION_DEG = 62.


def disc_offsets(east, north):
    inc, pa = np.deg2rad([INCLINATION_DEG,162.])
    return (east*np.sin(pa)+north*np.cos(pa),
            (east*np.cos(pa)-north*np.sin(pa))/np.cos(inc))


def stellar_origin(centre, hi, matrix):
    """Return the stellar origin in the gas frame, in disc arcseconds."""
    return disc_offsets(*(matrix @ (np.asarray(centre)-hi)))


def redistribute(radius, signed, edges):
    """Keep each measured annular sum after removing negative samples."""
    if (radius.shape != signed.shape or not np.isfinite(signed).all()
            or not np.all((radius >= edges[0]) & (radius < edges[-1]))):
        raise ValueError("Invalid samples or unaccounted outer flux")
    bins = np.searchsorted(edges, radius, side="right")-1
    def sums(weights):
        return np.bincount(bins, weights=weights, minlength=len(edges)-1)
    target = sums(signed)
    if (target < 0).any():
        raise ValueError("A negative annulus has no nonnegative mass representation")
    positive = np.maximum(signed, 0.)
    clipped = sums(positive)
    scale = np.divide(target, clipped, out=np.ones_like(target), where=clipped > 0)
    mass = positive*scale[bins]
    np.testing.assert_allclose(sums(mass), target, rtol=1e-11, atol=1e-7)
    return mass, target, scale


def prepare(sky, flux, reference):
    origin = SkyCoord(*CENTRE, frame="icrs")
    offsets = sky.transform_to(origin.skyoffset_frame())
    major, minor = disc_offsets(offsets.lon.arcsec, offsets.lat.arcsec)
    radius = np.hypot(major, minor)
    signed = flux*HI_MASS_PER_FLUX*DISTANCE_MPC**2
    mass, target, scale = redistribute(radius, signed, EDGES)
    for label, expected in (("r_inner_arcsec", EDGES[:-1]), ("r_outer_arcsec", EDGES[1:]),
                            ("pixels_in_source_mask", np.histogram(radius, EDGES)[0])):
        np.testing.assert_array_equal([float(row[label]) for row in reference], expected)
    # The archived histogram differences cumulative flux before scaling to mass.
    np.testing.assert_allclose(target, [float(row["detected_hi_mass_msun"]) for row in reference],
                               rtol=1e-10, atol=1e-4)
    return dict(major_arcsec=major, minor_arcsec=minor, signed_hi_msun=signed,
                hi_msun=mass, edges_arcsec=EDGES, annular_hi_msun=target,
                positive_rescale=scale, distance_mpc=DISTANCE_MPC)


def angular_audit(data):
    """Resolve angular mass changes without dividing by a faint ring's net flux."""
    x,y,signed,mass = (np.asarray(data[k],float) for k in
                       ("major_arcsec","minor_arcsec","signed_hi_msun","hi_msun"))
    edges = np.asarray(data["edges_arcsec"],float)
    if (x.ndim!=1 or not np.isfinite([x,y,signed,mass]).all() or not 0<signed.sum()<np.inf
            or edges.ndim!=1 or len(edges)<2 or edges[0]!=0 or not np.all(np.diff(edges)>0)):
        raise ValueError("Invalid angular mass samples")
    radius = np.hypot(x,y)
    expected,target,_ = redistribute(radius,signed,edges)
    np.testing.assert_allclose(mass,expected,rtol=1.e-11,atol=0.)
    bins = np.searchsorted(edges,radius,side="right")-1
    def sums(v):
        return np.bincount(bins,weights=v,minlength=len(target))
    change = mass-signed
    moved = sums(np.maximum(-signed,0.))
    # Large nearly positive rings can lose precision when their two
    # independently accumulated mass totals are divided.
    tol = 1.e-5+1.e-11*sums(abs(signed))
    if np.any(abs(sums(abs(change))-2*moved)>tol):
        raise ArithmeticError("Inconsistent redistributed mass")
    # A pixel exactly at the origin has no preferred direction.
    unit = np.divide(x+1j*y,radius,out=np.zeros_like(x,dtype=complex),where=radius>0)
    modes = {}
    for m in (1,2,3):
        phase = unit**m
        def moment(v):
            return np.column_stack((sums(v*phase.real),sums(v*phase.imag)))
        delta = moment(change)
        amplitude = np.linalg.norm(delta,axis=1)
        if np.any(amplitude>2*moved+tol):
            raise ArithmeticError("Angular change exceeds redistributed mass bound")
        modes[str(m)] = dict(signed_xy_msun=moment(signed).tolist(),
                             redistributed_xy_msun=moment(mass).tolist(),
                             change_xy_msun=delta.tolist(),
                             sum_ring_change_amplitudes_over_disc=float(amplitude.sum()/signed.sum()))
    return dict(edges_arcsec=edges.tolist(),annular_msun=target.tolist(),
                removed_negative_msun=moved.tolist(),modes=modes)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    archive = Path(__file__).resolve().parents[1]/"results/ngc1744_hi_1737671/measured/annuli.csv"
    with archive.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    args.output.mkdir()
    audit = {}
    for config in CONFIGS:
        sky, flux, _ = load_maps(args.data, config, distance_mpc=DISTANCE_MPC, source_label=1)
        reference = [r for r in rows if r["configuration"] == config and r["geometry"] == "Veronese2026"]
        data = prepare(sky, flux, reference)
        audit[config] = angular_audit(data)
        np.savez_compressed(args.output/f"{config}.npz", **data)
    (args.output/"angular_mass.json").write_text(json.dumps(audit,allow_nan=False,indent=2)+"\n")


if __name__ == "__main__":
    main()
