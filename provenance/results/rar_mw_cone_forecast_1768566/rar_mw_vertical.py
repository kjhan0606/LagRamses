"""Predict the fixed Paper III Milky Way vertical contrast without force data."""
from dataclasses import dataclass, replace
from itertools import product
from math import exp, pi
import os
from statistics import NormalDist

import numpy as np
from scipy.special import roots_legendre

from rar_isoquad import Sphere, check_projection, test_axis, write

# 4 pi G in kpc, solar mass, and 10^-11 m/s^2 units.
SOURCE_FACTOR = 4 * pi * 4.300917270e-6 * 0.003240779289
WINDOWS = ((13., .5), (9., 1.5))
WIDTH = .5
SOLAR_RADIUS = 8.2
POWER_THRESHOLD = NormalDist().inv_cdf(.95) + NormalDist().inv_cdf(.8)


@dataclass(frozen=True)
class Baryons:
    stellar_surface_density: float = 33.4  # Msun pc^-2 at SOLAR_RADIUS
    thin_length: float = 2.6
    thin_height: float = .3
    thick_length: float = 3.6
    thick_height: float = .9
    thick_midplane_ratio: float = .12
    gas_factor: float = 1.
    bulge_mass: float = 1.6e10

    def source(self, radius, height):
        """Return 4 pi G rho in (10^-11 m/s^2) per kpc."""
        thin = 1.e6 * self.stellar_surface_density / (
            2 * (self.thin_height + self.thick_midplane_ratio * self.thick_height)
        )
        stellar = thin * np.exp(-(radius - SOLAR_RADIUS) / self.thin_length - height / self.thin_height)
        stellar += thin * self.thick_midplane_ratio * np.exp(
            -(radius - SOLAR_RADIUS) / self.thick_length - height / self.thick_height
        )
        # Total hydrogen masses and exponential geometry from Misiriotis et al.
        # Multiply both phases by 1.36 for helium and metals.
        cutoff, atomic_length, atomic_height = 2.75, 18.24, .52
        inner = cutoff / atomic_length
        atomic_norm = 8.2e9 / (4 * pi * atomic_height * atomic_length**2 * (1 + inner) * exp(-inner))
        atomic = atomic_norm * np.exp(-radius / atomic_length - height / atomic_height) * (radius >= cutoff)
        molecular_norm = 1.3e9 / (4 * pi * .08 * 2.57**2)
        molecular = molecular_norm * np.exp(-radius / 2.57 - height / .08)
        bulge_size = .65
        bulge = 3 * self.bulge_mass * bulge_size**2 / (4 * pi * (radius**2 + height**2 + bulge_size**2)**2.5)
        return SOURCE_FACTOR * (stellar + bulge + 1.36 * self.gas_factor * (atomic + molecular))


def aperture(sphere, field, radius, height, order):
    nodes, weights = roots_legendre(order)
    radii, heights = np.meshgrid(radius + WIDTH / 2 * nodes, height + WIDTH / 2 * nodes, indexing="ij")
    weights = (np.outer(weights, weights) * radii / (4 * radius)).ravel()
    np.testing.assert_allclose(sum(weights), 1., rtol=0., atol=1.e-14)
    _, gz = sphere.force(field, radii.ravel(), heights.ravel())
    return weights @ (gz / heights.ravel())


def evaluate(sphere, baryons, order):
    newton = sphere.newton(baryons.source)
    excess = sphere.excess(newton)
    fields = np.array([
        [aperture(sphere, field, *window, order) for window in WINDOWS]
        for field in (newton, excess)
    ])
    assert np.isfinite(fields).all() and np.all(fields[0] > 0)
    return fields


def baryon_models():
    fiducial = Baryons()
    # This finite sensitivity set represents scenarios, not a posterior.
    models = {"fiducial": fiducial}
    for star, gas, length in product((-1, 1), repeat=3):
        models[f"star{star:+d}_gas{gas:+d}_length{length:+d}"] = replace(
            fiducial, stellar_surface_density=33.4 + 3 * star,
            gas_factor=1 + .3 * gas, thin_length=2.6 + .4 * length,
        )
    models["low_bulge"] = replace(fiducial, bulge_mass=1.2e10)
    models["high_bulge"] = replace(fiducial, bulge_mass=2.e10)
    models["lower_scaleheights"] = replace(fiducial, thin_height=.24, thick_height=.72)
    models["higher_scaleheights"] = replace(fiducial, thin_height=.36, thick_height=1.08)
    return models


def main():
    if not __debug__ or "SLURM_JOB_ID" not in os.environ:
        raise RuntimeError("Use a Slurm job with assertions")
    models = baryon_models()
    fiducial = models["fiducial"]
    check_projection()
    grids = {
        "medium": (256, 384, 512, (-8, 6), 16),
        "fine": (512, 768, 1024, (-8, 6), 24),
        "extended": (512, 768, 1024, (-10, 8), 24),
    }
    rows, values = [], {}
    for grid, (ell, nmu, perlog, span, order) in grids.items():
        sphere = Sphere(ell, nmu, perlog, span)
        test_axis(sphere, np.array([w[0] for w in WINDOWS]), np.array([w[1] for w in WINDOWS]))
        cases = {"fiducial": fiducial} if grid == "extended" else models
        values[grid] = {}
        for name, model in cases.items():
            b, y = evaluate(sphere, model, order)
            d = y[0] - y[1]
            values[grid][name] = np.stack((b, y))
            rows.append(dict(grid=grid, model=name, BP=b[0], BQ=b[1], YP=y[0], YQ=y[1],
                             D=d, sigmaD_80pct=d / POWER_THRESHOLD if d > 0 else 0.))
            print(grid, name, d, flush=True)
    write("forces", rows)
    bp = np.array([x[0] for x in values["fine"].values()])
    mono = np.array([x.sum(axis=0) for x in values["fine"].values()])
    paired = mono[:, None, :] - bp[None, :, :]
    names = list(values["fine"])
    subtractions = []
    for (i, p), (j, q) in product(enumerate(names), repeat=2):
        kp, kq = paired[i, j]
        subtractions.append(dict(qumond_model=p, baryon_template=q, KP=kp, KQ=kq, D=kp-kq))
    write("subtractions", subtractions)

    contrasts = {
        grid: {name: field[1, 0] - field[1, 1] for name, field in cases.items()}
        for grid, cases in values.items()
    }
    print("Largest medium-to-fine change in D", max(
        abs(contrasts["medium"][name] - contrasts["fine"][name]) for name in models
    ))
    print("Fiducial extension change in D",
          contrasts["extended"]["fiducial"] - contrasts["fine"]["fiducial"])


if __name__ == "__main__":
    main()
