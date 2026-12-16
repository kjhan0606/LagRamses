"""Compare native static BIMOND forces with a manufactured 3D continuum solution."""
import argparse
import ctypes as c
import json
from pathlib import Path
import runpy

import numpy as np

from rational_reference import fourth_order_force


def modes(n, specs):
    grid = np.meshgrid(*[(np.arange(n)+.5)/n]*3, indexing="ij", sparse=True)
    gradient = np.zeros((3, n, n, n))
    laplacian = np.zeros((n, n, n))
    second_derivatives = []
    for amplitude, wave, phase in specs:
        k = 2*np.pi*np.array(wave)
        theta = sum(component*coord for component, coord in zip(k, grid, strict=True)) + phase
        value = amplitude*np.cos(theta)
        gradient -= k[:, None, None, None]*(amplitude*np.sin(theta))
        laplacian -= (k @ k)*value
        second_derivatives.append((k, -value))
    return gradient, laplacian, second_derivatives


def sources(n, a0):
    diff, lap_diff, second = modes(n, (
        (.04, (1, 2, 0), -.5*np.pi),
        (.024, (0, 1, 1), 0.),
        (.01, (1, 0, -1), 0.),
    ))
    total, rhs_total, _ = modes(n, ((.025, (0, 0, 1), 0.), (.015, (1, -1, 0), -.5*np.pi)))
    magnitude = np.linalg.norm(diff, axis=0)
    mu = magnitude/(magnitude+4*a0)
    directional = sum(value*np.einsum("i,ijkl->jkl", k, diff)**2 for k, value in second)
    # The interaction derivative by itself is singular at zero. Its product in
    # div(mu grad(phi)) has a continuous zero limit there.
    divisor = magnitude*(magnitude+4*a0)**2
    rhs_diff = mu*lap_diff + np.divide(4*a0*directional, divisor, out=np.zeros_like(magnitude),
                                       where=magnitude > 0)
    densities = [4.+(rhs_total + sign*rhs_diff)/(8*np.pi) for sign in (1, -1)]
    if min(rho.min() for rho in densities) <= 0:
        raise ValueError("The manufactured densities must be positive")
    return densities, total, diff


def force_metrics(actual, reference):
    residual = np.linalg.norm(actual-reference, axis=0)
    ref_mag = np.linalg.norm(reference, axis=0)
    return dict(relative_l2=float(np.linalg.norm(residual)/np.linalg.norm(ref_mag)),
                peak_error_over_peak_signal=float(residual.max()/ref_mag.max()))


def check_action(history_path, a0):
    history = runpy.run_path(str(history_path))
    action = history["SignedRationalInteraction"]()
    mp = history["mp"]
    with mp.workdps(50):
        for value in ("0.001", "0.1", "1", "10"):
            g = mp.mpf(value)*mp.mpf(str(a0))
            z = (g/mp.mpf(str(a0)))**2
            _, prime, second, _, _ = action.jet(z)
            mu = 1-2*prime
            derivative = -4*second*g/mp.mpf(str(a0))**2
            np.testing.assert_allclose(float(mu), float(g)/(float(g)+4*a0), rtol=1e-14)
            np.testing.assert_allclose(float(derivative), 4*a0/(float(g)+4*a0)**2, rtol=1e-14)


def verify(kernel, n, a0):
    densities, expected_sum, expected_diff = sources(n, a0)
    ordinary, difference = (np.empty((n, n, n), order="F") for _ in range(2))
    count, status, residual = c.c_int(), c.c_int(), c.c_double()
    kernel(c.byref(c.c_int(n)), *(np.asfortranarray(rho) for rho in densities), c.byref(c.c_double(a0)),
           ordinary, difference, c.byref(count), c.byref(residual), c.byref(status))
    if status.value or not 0. <= residual.value <= 1.e-9:
        raise ValueError(f"Unconverged native mesh {n}: status={status.value}, residual={residual.value:.6e}")
    force_sum = fourth_order_force(2*ordinary-difference, 1/n)
    force_diff = fourth_order_force(difference, 1/n)
    return dict(n=n, iterations=count.value, residual=residual.value,
                sum=force_metrics(force_sum, -expected_sum),
                difference=force_metrics(force_diff, -expected_diff),
                ordinary=force_metrics(.5*(force_sum+force_diff), -.5*(expected_sum+expected_diff)),
                twin=force_metrics(.5*(force_sum-force_diff), -.5*(expected_sum-expected_diff)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("library", type=Path)
    p.add_argument("history", type=Path)
    args = p.parse_args()
    kernel = c.CDLL(str(args.library.resolve())).bimond_rational_grid_
    array = np.ctypeslib.ndpointer(dtype=np.float64, ndim=3, flags=("F_CONTIGUOUS", "ALIGNED"))
    integer, real = c.POINTER(c.c_int), c.POINTER(c.c_double)
    kernel.argtypes = [integer, array, array, real, array, array, integer, real, integer]
    kernel.restype = None
    a0 = .25
    check_action(args.history, a0)
    results = [verify(kernel, n, a0) for n in (16, 32, 64)]
    rates = {}
    for name in ("sum", "difference", "ordinary", "twin"):
        rates[name] = [float(np.log2(first[name]["relative_l2"]/second[name]["relative_l2"]))
                       for first, second in zip(results, results[1:])]
    print(json.dumps(dict(a0=a0, results=results, observed_l2_orders=rates), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
