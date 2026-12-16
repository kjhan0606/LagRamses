"""Scan the vertical annular contrast of centred, tilted oblate spheroids."""
import csv
import json
from itertools import product
from pathlib import Path
import sys

import numpy as np
from scipy.special import elliprd, roots_legendre

from rar_vorder import ellipsoid


def restoring_force(x, y, z, radius, q, tilt):
    """Return downward force in units of 2 pi G rho for positive z."""
    cosine, sine = np.cos(tilt), np.sin(tilt)
    xp = cosine*x - sine*z
    zp = sine*x + cosine*z
    radial2, vertical2 = (xp*xp + y*y)/radius**2, (zp/radius)**2
    b = 1. + q*q - radial2 - vertical2
    c = q*q*(1. - radial2) - vertical2
    # Inside the spheroid lambda is zero. Outside use the positive root.
    discriminant = np.sqrt(np.maximum(0., b*b - 4.*c))
    lam = np.where(c < 0., (-b + discriminant)/2., 0.)
    equatorial, polar = 1. + lam, q*q + lam
    ax = 2.*q/3.*elliprd(equatorial, polar, equatorial)
    az = 2.*q/3.*elliprd(equatorial, equatorial, polar)
    return -sine*ax*xp + cosine*az*zp


def aperture(centre, width, order, azimuths):
    nodes, weights = roots_legendre(order)
    r = centre[0]+.5*width*nodes[:, None, None]
    z = centre[1]+.5*width*nodes[None, :, None]
    phi = np.arange(azimuths)[None, None, :]*(2.*np.pi/azimuths)
    x, y, z = np.broadcast_arrays(r*np.cos(phi), r*np.sin(phi), z)
    w = np.broadcast_to(weights[:, None, None]*weights[None, :, None]*r, x.shape)
    return x, y, z, w / (w.sum()*centre[1])


def ratio(apertures, radius, q, tilt):
    kp, kq = [np.sum(restoring_force(x, y, z, radius, q, tilt)*weight)
              for x, y, z, weight in apertures]
    if min(kp,kq) <= 0.:
        raise ValueError("Nonpositive annular restoring force")
    return kp/kq


def validate():
    # A sphere must be rotation independent, and the aligned force must
    # reproduce the independently bracketed confocal solution.
    for radius, q, r, z in product((.7, 2., 4.), (.68, .9, 1.), (1.36, 3.79), (.75, 2.25)):
        expected = ellipsoid(radius, radius, radius*q, .7, r, z)[1]*z
        x, y = r*np.cos(.7), r*np.sin(.7)
        np.testing.assert_allclose(restoring_force(x, y, z, radius, q, 0.), expected, rtol=2e-13)
        if q == 1.:
            np.testing.assert_allclose(restoring_force(x, y, z, radius, q, .8), expected, rtol=2e-13)
    # The opposite sides of a centred component agree in a full annulus.
    x, y, z, weights = aperture((3.79, .75), .5, 8, 32)
    plus = np.sum(restoring_force(x, y, z, 3., .68, .7)*weights)
    minus = -np.sum(restoring_force(x, y, -z, 3., .68, .7)*weights)
    np.testing.assert_allclose(plus, minus, rtol=1e-13)


def main(path):
    validate()
    reference = json.loads(path.read_text())
    centres = reference["annulus_centres_kpc"]
    width = reference["full_width_kpc"]
    q_floor = reference["uniform_q_floor"]
    needed = 1./(1.-reference["worst"]["2_32_uniform"]["least_fraction"])
    coarse = [aperture(c, width, 8, 32) for c in centres]
    fine = [aperture(c, width, 16, 64) for c in centres]
    finer = [aperture(c, width, 32, 128) for c in centres]
    radii = np.geomspace(.1, 30., 97)
    qs = np.linspace(q_floor, 1., 13)
    rows = []
    for angle in (0, 10, 20, 30, 45, 60, 75, 90):
        tilt = np.deg2rad(angle)
        values = sorted((ratio(coarse, radius, q, tilt), i, j)
                        for i, radius in enumerate(radii) for j, q in enumerate(qs))
        candidates = set()
        # Refine parameter cells around the eight strongest coarse cases.
        for _, i, j in values[-8:]:
            for radius, q in product(np.geomspace(radii[max(0,i-1)], radii[min(i+1,len(radii)-1)], 7),
                                     np.linspace(qs[max(0,j-1)], qs[min(j+1,len(qs)-1)], 5)):
                candidates.add((radius, q))
        ranked = sorted((ratio(fine, r, q, tilt), r, q) for r, q in candidates)
        verified = [(ratio(finer, r, q, tilt), v, r, q) for v, r, q in ranked[-8:]]
        result, previous, radius, q = max(verified)
        rows.append(dict(tilt_deg=angle, ratio=result, previous_quadrature_ratio=previous,
                         radius_kpc=radius, axis_ratio=q, required_ratio=needed,
                         coarse_shapes=len(values), refined_shapes=len(candidates)))
    assert rows[0]["ratio"] <= 1.+1e-10
    with Path("tilt.csv").open("x") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__=="__main__":
    main(Path(sys.argv[1]))
