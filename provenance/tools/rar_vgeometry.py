"""Test the fixed vertical annuli with misaligned or displaced triaxial components."""
import csv
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from scipy.special import elliprd

from rar_vtilt import aperture, restoring_force


def projected_force(x, y, z, radius, intermediate, q, tilt, twist, offset):
    """Return downward acceleration per 2 pi G rho in the disc coordinates."""
    x, z = x-offset[0], z-offset[1]
    cosine, sine = np.cos(tilt), np.sin(tilt)
    ct, st = np.cos(twist), np.sin(twist)
    u = cosine*x-sine*z
    local = np.stack((ct*u+st*y, -st*u+ct*y, sine*x+cosine*z))/radius
    squares = local**2
    axes = np.array([1., intermediate**2, q*q]).reshape((-1,) + (1,)*x.ndim)
    outside = np.sum(squares/axes, axis=0) > 1.
    low, high = np.zeros_like(x), np.sum(squares, axis=0)
    for _ in range(38):
        mid = .5*(low+high)
        below = np.sum(squares/(axes+mid), axis=0) > 1.
        low, high = np.where(below, mid, low), np.where(below, high, mid)
    confocal = axes + np.where(outside, .5*(low+high), 0.)
    a, b, c = confocal
    projection = (-ct*sine, st*sine, cosine)
    forces = (elliprd(b, c, a), elliprd(a, c, b), elliprd(a, b, c))
    return 2.*intermediate*q*radius/3.*sum(v*axis*f for v, axis, f in zip(projection, local, forces, strict=True))


def annulus_pair(apertures, radius, intermediate, q, tilt, twist, offset):
    result = []
    for x, y, z, weights in apertures:
        symmetric = .5*(projected_force(x, y, z, radius, intermediate, q, tilt, twist, offset)
                         - projected_force(x, y, -z, radius, intermediate, q, tilt, twist, offset))
        result.append(np.sum(symmetric*weights))
    return tuple(result)


def validate():
    x = np.array([.2, 1.36, 3.79])
    y = np.array([.1, .6, .8])
    z = np.array([.1, 2.25, .75])
    for radius, twist in product((.7, 2., 4.), (0., .73)):
        measured = projected_force(x, y, z, radius, 1., .78, .61, twist, (0., 0.))
        reference = restoring_force(x, y, z, radius, .78, .61)
        np.testing.assert_allclose(measured, reference, rtol=9e-12, atol=1e-14)
    shift = (0.5, 0.2)
    matched = projected_force(x, y, z, 2., .8, .7, .61, .73, shift)
    inverted = projected_force(-x, -y, -z, 2., .8, .7, .61, .73, tuple(-v for v in shift))
    np.testing.assert_allclose(matched, -inverted, rtol=1e-13, atol=1e-14)


def main(source):
    validate()
    reference = json.loads(source.read_text())
    centres, width = reference["annulus_centres_kpc"], reference["full_width_kpc"]
    needed = 1./(1.-reference["worst"]["2_32_uniform"]["least_fraction"])
    q_floor = reference["uniform_q_floor"]
    windows = [[aperture(c, width, order, az) for c in centres]
               for order, az in ((5, 20), (12, 48), (24, 96))]
    offsets = [(0., 0.)] + [(r, 0.) for r in (.25, .5, 1.)] + [(0., h) for h in (.25, .5, 1.)]
    offsets += [(.5, .5), (1., 1.)]
    shape_grid = [
        (r, p, q, tilt, twist)
        for r, q, tilt, twist in product(np.geomspace(.25, 12., 25), (q_floor, .8, 1.),
                                          np.deg2rad((0., 30., 60., 90.)), np.deg2rad((0., 45., 90.)))
        for p in sorted({q, max(.85,q), 1.})
    ]
    summary = []
    for offset in offsets:
        coarse, excluded = [], 0
        for shape in shape_grid:
            kp, kq = annulus_pair(windows[0], *shape, offset)
            if kq <= 0. or kp <= 0.:
                excluded += 1
                continue
            coarse.append((kp/kq, shape))
        refined = []
        for _, shape in sorted(coarse, reverse=True)[:16]:
            kp,kq = annulus_pair(windows[1], *shape, offset)
            assert min(kp,kq)>0.
            refined.append((kp/kq, shape))
        final = []
        for previous, shape in sorted(refined, reverse=True)[:5]:
            kp,kq = annulus_pair(windows[2], *shape, offset)
            assert min(kp,kq)>0.
            final.append((kp/kq, previous, shape))
        ratio, previous, shape = max(final)
        radius, p, q, tilt, twist = shape
        summary.append(dict(planar_offset_kpc=offset[0], height_offset_kpc=offset[1],
                            ratio=ratio, previous_quadrature_ratio=previous, required_ratio=needed,
                            radius_kpc=radius, intermediate_ratio=p, short_ratio=q, tilt_deg=np.rad2deg(tilt),
                            twist_deg=np.rad2deg(twist), shapes=len(shape_grid), nonpositive=excluded))
    with Path("geometry.csv").open("x") as stream:
        writer = csv.DictWriter(stream, list(summary[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(summary)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
