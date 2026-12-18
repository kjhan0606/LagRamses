"""Conditional Newtonian and QUMOND acceleration predictions on angular rings."""
import argparse
import csv
from pathlib import Path

import numpy as np

from ngc2403_fr02_periodic_boxes import FOUR_PI, phantom_rhs, poisson, ring_speeds, slabs

PC_CM = 3.0856775814913673e18
G_CGS = 6.67430e-8
MSUN_G = 1.98847e33
G_SIGMA = G_CGS * MSUN_G / PC_CM**2
TIME_UNIT = np.sqrt(PC_CM**3 / (G_CGS * MSUN_G))
A0 = 1.2e-8 / G_SIGMA
PRIORS = ('constant_sfr_broad', 'broad_formed_mass')
# One numerical length unit per observed beam. A fixed angular aspect
# ratio and surface density give the same acceleration at any distance.
CASES = ((128, .125, .1, .1, 1.), (256, .0625, .1, .1, 1.),
         (256, .125, .1, .1, 1.), (128, .125, .2, .2, 2.))


def read(path):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream))


def surface_profiles(stellar, hydrogen, source, prior, radius, tail, half_box):
    name = source['name']
    beam = float(source['beam_major_arcsec'])
    rings = [r for r in stellar if r['name'] == name and r['prior'] == prior
             and r['template_lines'] == '1']
    rings.sort(key=lambda r: float(r['inner_arcsec']))
    inner = np.array([float(r['inner_arcsec']) / beam for r in rings])
    outer = np.array([float(r['outer_arcsec']) / beam for r in rings])
    mass = np.array([float(r['sigma_star_p50']) for r in rings])
    if not len(rings) or not np.allclose(inner, np.r_[0., outer[:-1]]):
        raise ValueError(f'{name}: incomplete contiguous stellar profile')
    # Constant surface density within each measured optical annulus.
    # The final measured annulus is followed by an explicit taper.
    index = np.minimum(np.searchsorted(outer, radius, side='right'), len(mass)-1)
    sigma_star = mass[index] * np.clip((outer[-1] + tail - radius) / tail, 0., 1.)
    gas = [r for r in hydrogen if r['name'] == name and r['variant'] == 'nominal']
    gas.sort(key=lambda r: float(r['radius_arcsec']))
    nodes = np.array([float(r['radius_arcsec']) / beam for r in gas])
    density = np.array([float(r['sigma_hi_msun_pc2']) for r in gas])
    cutoff = float(source['supported_radius_arcsec']) / beam
    sigma_gas = 1.36 * np.interp(radius, nodes, density, right=0.)
    sigma_gas *= np.clip((cutoff + tail - radius) / tail, 0., 1.)
    if max(outer[-1], cutoff) + tail >= half_box:
        raise ValueError(f'{name}: source must fit comfortably within box')
    return sigma_star, sigma_gas


def solve(stellar, hydrogen, source, prior, case, workers):
    n, dx, star_height, gas_height, tail = case
    centers = (np.arange(n) + .5) * dx
    radius = np.hypot(centers[:, None], centers[None, :])
    star, gas = surface_profiles(stellar, hydrogen, source, prior, radius, tail, n*dx)
    heights = [np.exp(-(centers-dx/2)/h) * (-np.expm1(-dx/h))/(2*dx)
               for h in (star_height, gas_height)]

    def make_rhs():
        rhs = np.empty((n, n, n), dtype=float)
        for block in slabs(n):
            rhs[block] = FOUR_PI * (star[block, :, None] * heights[0]
                                   + gas[block, :, None] * heights[1])
        return rhs

    ring_count = int(source['full_stellar_annuli'])
    rings = np.arange(ring_count) + .5
    radius_kpc = rings / 1000.
    phi = poisson(make_rhs(), workers, dx=dx)
    # One pc per beam is a unit choice, and the artificial circular speeds
    # are immediately converted back to physical accelerations.
    v_newton = ring_speeds(phi, radius_kpc, PC_CM, TIME_UNIT, dx=dx)
    rhs = make_rhs()
    phantom_rhs(phi, A0, rhs, dx=dx)
    del phi
    phi = poisson(rhs, workers, dx=dx)
    v_qumond = ring_speeds(phi, radius_kpc, PC_CM, TIME_UNIT, dx=dx)
    factor = 1.e10 / (rings * PC_CM) * .01  # (km/s)^2 / cm -> m/s^2
    return [dict(name=source['name'], prior=prior, full_nmesh=2*n,
                 full_box_beams=2*n*dx, cell_beams=dx, star_height_beams=star_height,
                 gas_height_beams=gas_height, taper_beams=tail,
                 radius_beams=r, radius_arcsec=r*float(source['beam_major_arcsec']),
                 g_baryon_m_s2=vn**2*f, g_qumond_m_s2=vq**2*f,
                 g_ratio=(vq/vn)**2)
            for r,vn,vq,f in zip(rings,v_newton,v_qumond,factor,strict=True)]


def main(candidates, stellar, hydrogen, output, workers, expected=7):
    candidates, stellar, hydrogen = map(read, (candidates, stellar, hydrogen))
    if len(candidates) != expected or len({r['name'] for r in candidates}) != expected:
        raise ValueError('Unexpected candidate count')
    rows = []
    for source in candidates:
        for prior in PRIORS:
            for case in CASES:
                rows.extend(solve(stellar, hydrogen, source, prior, case, workers))
                print(source['name'], prior, case, flush=True)
    with output.open('x', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('candidates', 'stellar', 'hydrogen', 'output'):
        parser.add_argument(name, type=Path)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    main(args.candidates, args.stellar, args.hydrogen, args.output, args.workers)
