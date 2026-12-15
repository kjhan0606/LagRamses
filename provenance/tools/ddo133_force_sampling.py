"""Poisson sampling error of the unsoftened l=2, m=2 force in the fitted annulus."""
import json
import sys
from pathlib import Path

import numpy as np
from astropy.constants import G
from ddo133_quadrupole import A, KPC, VIEWS, modes, basis, solve, read, write_csv

GRAV = G.to_value("kpc km2 / (s2 solMass)")


def moments(r, den, coeff):
    # Integrate over source radius s. Each evaluation radius is a shell edge.
    lo, hi = r[:-1], r[1:]
    zone = np.array_split(np.arange(len(lo)), 4)
    c = np.empty(len(lo), complex)
    for ids, z in zip(zone, coeff):
        c[ids] = z
    x, w = np.polynomial.legendre.leggauss(8)
    s = (lo[:, None] + hi[:, None] + (hi-lo)[:, None]*x)/2
    dgm = 1.5*den[1:, None]*s**2*(hi-lo)[:, None]*w
    gm = dgm.sum(axis=1)
    np.testing.assert_allclose(gm, den[1:]*np.diff(r**3), rtol=1e-11)
    R = r[:, None, None]
    inner = s < R
    kernel = np.stack((np.where(inner, -.6*s**2/R**4, .4*R/s**3),
                       -.4j*np.where(inner, s**2/R**4, R/s**3)))
    mean = (kernel * dgm * c[:, None]).sum(axis=(-1, -2))
    # Poisson second moment, including fluctuations in the shell population.
    noise = 7.5 * GRAV * (abs(kernel)**2*dgm).sum(axis=(-1, -2))
    a = np.r_[0., np.cumsum(3*den[1:]*np.diff(r**7)/7)] / r**8
    b = np.r_[np.cumsum((-den[1:]*np.diff(r**-3))[::-1])[::-1], 0.] * r**2
    exact = 7.5*GRAV*np.array([.36*a+.16*b, .16*(a+b)])
    np.testing.assert_allclose(noise, exact, rtol=1e-10, atol=0)
    return mean, noise, np.array([gm[ids].sum()/GRAV for ids in zone])


def main(base, out):
    out.mkdir()
    fits = read(base/"ddo133_quadrupole_1754656/products/quadrupoles.csv")
    config = json.loads(Path("provenance/results/lcdm_photometric_l12_inputs_1578517/preparation.json").read_text())
    m12, = [t["cdm_particle_mass_msun"] for t in config["targets"] if t["group"] == 434 and t["level"] == 12]
    rows, profiles = [], []
    r = A*KPC
    with np.load(base/"ddo133_remap_1754481/products/fields.npz") as src:
        np.testing.assert_array_equal(src["angles"], VIEWS)
        for k, (gp, qp) in enumerate(src["planes"]):
            g, N = modes(gp)
            q, F = modes(qp)
            e, v, den = solve(r, g*r, np.sqrt(q*r), False)
            assert e == 0 and min(den) > 0
            fit = [f for f in fits if int(f["view"]) == k and f["zones"] == "4"]
            np.testing.assert_array_equal([float(f["inner"]) for f in fit], [64,101,138,174])
            c = np.array([complex(float(f["real"]), float(f["imag"])) for f in fit])
            mean, var, mass = moments(r, den, c)
            np.testing.assert_allclose(mean, basis(r, den, 4)@c, atol=1e-9)
            target = F[2]-N[2]
            residual = target-mean
            gap = np.linalg.norm(residual)
            np.testing.assert_allclose(gap/np.linalg.norm(target), float(fit[0]["relative_residual"]))
            local = np.linalg.norm(residual, axis=0)
            assert min(local) > 0
            for level in (11,12,13,14):
                mp = m12*8.**(12-level)
                rms = np.sqrt(mp*var.sum(axis=0))
                ratio = rms/local
                rows.append(dict(view=k,level=level,particle_msun=mp,
                    min_zone_count=min(mass)/mp,annulus_count=mass.sum()/mp,
                    noise_over_gap=np.linalg.norm(rms)/gap,
                    peak_local_ratio=ratio.max(),peak_arcsec=A[ratio.argmax()],
                    radii_above_third=int(sum(ratio>1/3)),
                    max_particle_msun_for_third=mp/(3*ratio.max())**2))
                if level == 12:
                    for i, angle in enumerate(A):
                        profiles.append(dict(view=k,arcsec=angle,r_kpc=r[i],gap=local[i],
                            radial_rms=np.sqrt(mp*var[0,i]),tangential_rms=np.sqrt(mp*var[1,i]),
                            noise_over_gap=ratio[i]))
    write_csv(out/"summary.csv", rows)
    write_csv(out/"level12.csv", profiles)


if __name__ == "__main__":
    main(*map(Path, sys.argv[1:]))
