"""Compare NGC 2403 acceleration shapes using the covariance of overlapping rings."""

import argparse
import csv
import io
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular

from ngc2403_external_halo import dm_v2
from ngc2403_radial_contrast import HALO_CURVES, RESULTS, STRIDES, contrast_weights, read_rings
from ngc2403_cpu512_radial_holdout import sha256


def contrasts(radius, width=None, origin=0., strides=STRIDES):
    """Keep triplets within each radial bin; span only depends on the retained bins."""
    radius = np.asarray(radius, dtype=float)
    if radius.ndim != 1 or len(radius) < 3 or np.any(np.diff(radius) <= 0) or np.any(radius <= 0):
        raise ValueError("Need increasing positive ring radii")
    labels = np.zeros(len(radius), dtype=int) if width is None else np.floor((radius-origin)/width).astype(int)
    windows = []
    for stride in strides:
        triplets, weights = contrast_weights(np.log10(radius), stride)
        keep = labels[triplets[:, 0]] == labels[triplets[:, 2]]
        triplets, weights = triplets[keep], weights[keep]
        rows = np.zeros((len(triplets), len(radius)))
        rows[np.arange(len(rows))[:, None], triplets] = weights
        windows.append(rows)
    return np.vstack(windows), labels


def shape_coordinates(windows, cholesky):
    """Map ring log accelerations to independent, unit-variance shape coordinates."""
    if not len(windows):
        return np.empty((0, len(cholesky)))
    # W L = U S V^T. Only the row space of W L carries measured shape information.
    _, singular, vt = np.linalg.svd(windows @ cholesky, full_matrices=False)
    tol = max(windows.shape) * np.finfo(float).eps * singular[0]
    retained = vt[singular > tol]
    return solve_triangular(cholesky.T, retained.T, lower=False).T


def scores(transform, observed, qumond, halo):
    dq = transform @ (observed-qumond)
    dn = transform @ (observed-halo)
    difference = transform @ (qumond-halo)
    return dict(model_distance=np.linalg.norm(difference), chi2_qumond=dq @ dq, chi2_nfw=dn @ dn,
                chi2_nfw_minus_qumond=(2*dq+difference) @ difference)


def interval_triplets(radius, labels, sigma):
    """Weights for testing affine feasibility of two profiles with ringwise error boxes."""
    triples = [t for group in np.unique(labels) for t in combinations(np.flatnonzero(labels == group), 3)]
    i, j, k = np.asarray(triples, dtype=int).reshape(-1, 3).T
    x = np.log10(radius)
    weight = (x[j]-x[i])/(x[k]-x[i])
    halfwidth = (1-weight)*sigma[i] + sigma[j] + weight*sigma[k]
    return i, j, k, weight, halfwidth


def box_contact(triplets, radius, difference):
    i, j, k, w, halfwidth = triplets
    if not len(j):
        return dict(box_contact=0., left_kpc=None, middle_kpc=None, right_kpc=None)
    contrast = difference[j] - (1-w)*difference[i] - w*difference[k]
    contact = abs(contrast)/(2*halfwidth)
    n = np.argmax(contact)
    return dict(box_contact=contact[n], left_kpc=radius[i[n]], middle_kpc=radius[j[n]], right_kpc=radius[k[n]])


def radial_tests(radius):
    yield "whole curve", None, 0., None
    for width in (2., 4.):
        for origin in (0., width/2):
            yield "within bins", width, origin, None
    # Individual unshifted bins localize the shape differences. Their distances
    # are marginal and need not add in quadrature when errors correlate.
    for width in (2., 4.):
        for label in np.unique(np.floor(radius/width).astype(int)):
            if np.count_nonzero((radius >= width*label) & (radius < width*(label+1))) >= 3:
                yield "single bin", width, 0., label


def measure(rings, haloes):
    nominal = haloes[haloes["distance_mpc"] == 3.16]
    offsets = {(h["stellar_offset_dex"], h["c_offset_dex"]) for h in nominal}
    if len(nominal) != 9 or offsets != set(product((-.15, 0., .15), (-.11, 0., .11))):
        raise ValueError("Missing calibrated halo scenarios at the adopted distance")
    ref = np.sort(rings[rings["stellar_ml"] == 0.5], order="radius_kpc")
    radius, speed, error = (ref[k] for k in ("radius_kpc", "vobs", "sigma_vobs"))
    if len(radius) != 64 or not np.all(np.isfinite([radius,speed,error])) or np.any(np.minimum(speed,error) <= 0):
        raise ValueError("Unexpected NGC 2403 ring sample")
    sigma = 2*error/(np.log(10)*speed)
    observed = 2*np.log10(speed) - np.log10(radius)
    profiles = []
    for ml in (0.29, 0.41, 0.5, 0.7):
        tab = np.sort(rings[rings["stellar_ml"] == ml], order="radius_kpc")
        for field in ("radius_kpc", "vobs", "sigma_vobs"):
            np.testing.assert_array_equal(tab[field], ref[field])
        for h in nominal:
            v2 = tab["vbar"]**2 + dm_v2(radius,h["dmo_m200c_msun"],h["r200c_kpc"],h["concentration"])
            ds, dc = h["stellar_offset_dex"], h["c_offset_dex"]
            if ds == dc == 0.:
                np.testing.assert_allclose(np.sqrt(v2), tab["vnfw"], rtol=2e-12)
            q, n = 2*np.log10(tab["vqumond"])-np.log10(radius), np.log10(v2)-np.log10(radius)
            if not np.all(np.isfinite([q,n])):
                raise ValueError("Nonfinite model acceleration")
            profiles.append((ml, ds, dc, q, n))

    covariance = {}
    for length in (0., 0.5, 2.):
        corr = np.eye(len(radius))
        if length:
            corr = 0.5*corr + 0.5*np.exp(-np.abs(radius[:,None]-radius[None,:])/length)
        covariance[length] = sigma[:, None] * corr * sigma[None, :]
    for kind, width, origin, label in radial_tests(radius):
        select = np.ones(len(radius), dtype=bool) if label is None else np.floor(radius/width) == label
        radii = radius[select]
        W, groups = contrasts(radii, width, origin)
        triples = interval_triplets(radii, groups, sigma[select])
        expected_rank = sum(np.maximum(0, np.unique(groups, return_counts=True)[1]-2))
        coordinates = {}
        for length, cov in covariance.items():
            T = shape_coordinates(W, np.linalg.cholesky(cov[np.ix_(select,select)]))
            if len(T) != expected_rank:
                raise ValueError("Contrast rank inconsistent with the number of independent ring shapes")
            coordinates[length] = T
        for ml, ds, dc, q, n in profiles:
            if kind == "single bin" and (ds or dc):
                continue
            bounds = box_contact(triples, radii, (q-n)[select])
            for length, T in coordinates.items():
                yield dict(scope=kind, width_kpc=width, origin_kpc=origin, first_ring_kpc=radii[0],
                           last_ring_kpc=radii[-1], rings=len(radii), windows=len(W), rank=len(T),
                           correlation_length_kpc=length, stellar_ml=ml, stellar_offset_dex=ds,
                           concentration_offset_dex=dc, **bounds, **scores(T, observed[select], q[select], n[select]))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    data, _ = read_rings(HALO_CURVES)
    directory = RESULTS / HALO_CURVES
    path = directory/"halo.csv"
    hashes = dict(line.split()[::-1] for line in (directory/"results.sha256").read_text().splitlines())
    if sha256(path) != hashes[path.name]:
        raise ValueError("Halo table checksum mismatch")
    haloes = np.genfromtxt(io.BytesIO(path.read_bytes()), names=True, delimiter=",")
    rows = list(measure(data, haloes))
    with args.output.open("x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
