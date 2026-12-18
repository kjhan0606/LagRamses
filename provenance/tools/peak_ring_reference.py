"""Isolated acceleration from a smooth disc and a ring of spherical Gaussians."""
import csv
import numpy as np
from scipy.special import erf
from peak_disc_multipoles import gm, gradient, solve


def mixture(r, mu, q, order):
    disc_r, disc_z = gradient(r, mu, q, order)
    z = r[:, None]*mu
    R = r[:, None]*np.sqrt(1-mu**2)
    # Midpoints on half a circle. Reflection gives the full annulus.
    count = order//2
    R0 = 2.18
    ct = np.cos(np.pi*(np.arange(count)+.5)/count)
    dr = R[:, :, None]-R0*ct
    d = np.sqrt(dr**2 + R0**2*(1-ct**2) + z[:, :, None]**2)
    u = d/.19
    kernel = (erf(u/np.sqrt(2))-np.sqrt(2/np.pi)*u*np.exp(-.5*u*u))/d**3
    return (.95*disc_r+.05*gm*(kernel*dr).mean(axis=2),
            .95*disc_z+.05*gm*z*kernel.mean(axis=2))


def speeds(radius, order, degree):
    values = []
    for source in (gradient, mixture):
        gn, linear, gq, alg = solve(radius, .25, degree, order, source)
        np.testing.assert_allclose(gn, linear, rtol=1.e-7)
        values.extend([gn, gq, alg])
    return np.sqrt(radius*np.array(values))


prior = np.genfromtxt("comparison.tsv", names=True)
with open("reference.tsv", "x") as stream:
    w = csv.writer(stream, delimiter="\t", lineterminator="\n")
    w.writerow("r smooth_N smooth_Q smooth_alg ring_N ring_Q ring_alg max_change_kms".split())
    for radius in np.unique(np.r_[np.arange(150, 291, 5), 177, 218, 257])/100:
        lo = speeds(radius, 96, 64)
        hi = speeds(radius, 144, 112)
        change = abs(hi-lo).max()
        if radius in prior["kpc"]:
            np.testing.assert_allclose(hi[1], prior["vQ"][prior["kpc"]==radius], rtol=1.e-7)
        w.writerow([radius, *hi, change])
        assert change < .001
