"""Screen fixed PHANGS annuli with axisymmetric baryonic force estimates."""
import argparse
from itertools import combinations, product
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ellipk
from scipy.optimize import linprog

from vla_angst_metadata import ROOT, position, read_csv, write_csv

G = 4.30091727e-6  # kpc (km/s)^2 / solar mass
FIELDS = ("Sigma_star", "Sigma_atom", "Sigma_mol")


def forces(r, sigma, epsilon, order=16, step=.001):
    # Piecewise uniform annuli, 0.5 kpc wide. Differentiate their potential.
    nodes, weights = leggauss(order)
    source = r[:, None] + .25 * nodes
    mass_weights = source * (.25 * weights) * 1e6  # pc^2 per kpc^2
    def potential(target):
        radius = target[:, None, None]
        denom = (radius + source)**2 + epsilon**2
        m = 4 * radius * source / denom
        ring = np.sum(ellipk(m) / np.sqrt(denom) * mass_weights, axis=2)
        return -4 * G * (ring @ sigma)
    return (potential(r + step) - potential(r - step)) / (2 * step)


def check_kernel():
    # Compare two signed ring forces to a direct angular and radial quadrature.
    r = np.array([.25, .75, 1.25, 1.75])
    sigma = np.array([[0.], [0.], [1.], [0.]])
    u, w = leggauss(64)
    s = 1.25 + .25 * u[:, None]
    theta = np.pi * (u + 1)
    for e in (.25, .5):
        analytic = forces(r, sigma, e)[:, 0]
        for j in (0, 3):
            x = r[j] - s * np.cos(theta)
            d2 = (r[j]-s)**2 + 2*r[j]*s*(1-np.cos(theta)) + e**2
            direct = G*1e6*np.pi*.25*np.sum(w[:,None]*w*s*x/d2**1.5)
            np.testing.assert_allclose(analytic[j], direct, rtol=3e-5)
        assert analytic[0] < 0 < analytic[3]


def membership(hosts):
    points = position(hosts, "RA_DEG", "DEC_DEG")
    lists = [
        ("rar_feature_sample_20261203/centres.csv", "name", "ra_deg", "dec_deg", False),
        ("lvhis_inputs/positions.csv", "name", "ra", "dec", False),
        ("halogas_1762090/screen.csv", "name", "ra", "dec", False),
        ("mhongoose_centres/geometry.csv", "galaxy", "centre_ra", "centre_dec", True),
        ("mhongoose_centres/geometry.csv", "galaxy", "survey_ra", "survey_dec", True),
        ("vla_angst_metadata/screen.csv", "name", "ra", "dec", True),
    ]
    separations = []
    names = []
    for filename, name, ra, dec, sexagesimal in lists:
        rows = read_csv(ROOT / filename)
        catalog = position(rows, ra, dec, sexagesimal)
        j, distance, _ = points.match_to_catalog_sky(catalog)
        separations.append(distance.arcsec)
        names.append([rows[i].get("catalogue", filename.split("/")[0])+" "+rows[i][name] for i in j])
    near = np.argmin(separations, axis=0)
    return [(names[k][i], separations[k][i]) for i, k in enumerate(near)]


def common_weights(fields, pairs):
    """Find one mass vector that works in both pairs on all four disc models."""
    ratio = 10**.03
    constraints, positive = [], []
    for i, j in pairs:
        a, b = fields[:, i], fields[:, j]
        constraints.extend((a-ratio*b, b-ratio*a))
        positive.extend((a, b))
    H, A = np.vstack(constraints), np.vstack(positive)
    scale = np.max(np.abs(A), axis=1)
    if np.any(scale == 0):
        return None
    # Maximize the smallest inward force, in units of its largest component.
    cut = H / np.maximum(np.max(np.abs(H), axis=1)[:,None], 1e-30)
    upper = np.vstack((np.column_stack((cut, np.zeros(len(cut)))),
                       np.column_stack((-A/scale[:,None], np.ones(len(A))))))
    result = linprog([0.,0.,0.,-1.], A_ub=upper, b_ub=np.zeros(len(upper)),
                     bounds=((.6,1.4),(.8,1.2),(.5,2.),(0,None)), method="highs")
    if result.status == 2:
        return None
    if not result.success or result.x[3] <= 1e-9:
        raise RuntimeError("Unresolved mass feasibility: " + result.message)
    weights = result.x[:3]
    g = fields @ weights
    discrepancy = max(np.max(np.abs(np.log10(g[:,i]/g[:,j]))) for i,j in pairs)
    if not np.isfinite(discrepancy) or discrepancy > .0300001:
        raise ValueError("Mass solution fails the log-space recheck")
    return weights, discrepancy


def annular_profile(profile):
    r = np.array([float(row["r_gal"]) for row in profile])
    np.testing.assert_allclose(r, .25 + .5*np.arange(len(r)), atol=1e-6, rtol=0)
    sigma = np.array([[float(row[k] or "nan") for k in FIELDS] for row in profile])
    bad = np.flatnonzero(~np.all(np.isfinite(sigma) & (sigma >= 0), axis=1))
    n = bad[0] if len(bad) else len(r)
    r, sigma = r[:n], sigma[:n]
    targets = np.flatnonzero((r > 7.) & (r <= .5*n - 2.))
    return r, sigma, targets


def force_pairs(r, sigma, targets):
    n = len(r)
    widths = np.array(list(product((.6, 1.4), (.8, 1.2), (.5, 2.))))
    variants, components = [], []
    for end, epsilon in product((n, n-2), (.25, .5)):
        field = forces(r[:end], sigma[:end], epsilon)[targets]
        if not variants:
            np.testing.assert_allclose(field, forces(r[:end], sigma[:end], epsilon, 24, .0005)[targets],
                                       rtol=2e-4, atol=.0003)
        weights = np.vstack((np.ones(3), widths))
        variants.append(field @ weights.T)
        components.append(field)
    # At a fixed geometry every pair inequality is linear in the three mass weights.
    g = np.array(variants)
    pairs = []
    for i, j in combinations(range(len(targets)), 2):
        if r[targets[j]] - r[targets[i]] < 2 - 1e-6:
            continue
        both_positive = (g[:, i] > 0) & (g[:, j] > 0)
        ratios = np.full_like(g[:, i], np.inf)
        np.divide(g[:, i], g[:, j], out=ratios, where=both_positive)
        discrepancy = np.max(np.abs(np.log10(ratios)), axis=0)
        pairs.append((i, j, discrepancy[0], np.max(discrepancy)))
    return components, pairs


def projected_half_gap(host):
    inc = float(host["INCL_DEG"])
    d = float(host["DIST_MPC"])
    return np.rad2deg(1/(1000*d)) * 3600 * np.cos(np.deg2rad(inc))/2


def scan(host, profile, prior, *, nominal_beam=False):
    r, sigma, targets = annular_profile(profile)
    n = len(r)
    row = dict(galaxy=host["galaxy"], prior_name=prior[0], prior_arcsec=prior[1],
               n_profile=len(profile), n_contiguous=int(n), n_eligible=0, n_geometric=0,
               n_nominal=0, n_robust=0, n_possible=None if nominal_beam else 0)
    row["n_eligible"] = len(targets)
    if len(targets) < 4:
        return row, []
    components, pairs = force_pairs(r, sigma, targets)
    size = projected_half_gap(host)
    selected = []
    # Four distinct rings specify at most three admissible pairings.
    length = len(targets)
    # For each three gaps in units of one bin, translate the configuration across
    # the contiguous eligible annuli and count all legal two-pair assignments.
    beam_cut = 0. if nominal_beam else 6.
    min_bins = max(1, int(np.ceil(beam_cut / (.5 * size))))
    for p in range(min_bins, length):
        for q in range(min_bins, length-p):
            for t in range(min_bins, length-p-q):
                assignments = int(min(p,t) >= 4) + int(min(p+q,q+t) >= 4) + int(q >= 4)
                row["n_geometric"] += (length-p-q-t) * assignments
    if not row["n_geometric"]:
        return row, selected
    components = np.array(components)
    inspected = 0
    if nominal_beam:
        pairs = [pair for pair in pairs if pair[2] <= .03]
    for (a, b, nom1, rob1), (c, d2, nom2, rob2) in combinations(pairs, 2):
        quartet = [a,b,c,d2]
        if len(set(quartet)) < 4:
            continue
        radii = r[targets[quartet]]
        gap = min(np.diff(sorted(radii)))
        beam_limit = gap * size
        if beam_limit < beam_cut:
            continue
        inspected += 1
        if nominal_beam:
            coefficients, deviation = np.ones(3), max(nom1, nom2)
        else:
            solution = common_weights(components, ((a,b),(c,d2)))
            if solution is None:
                assert max(nom1, nom2) > .03
                continue
            coefficients, deviation = solution
            row["n_possible"] += 1
        row["n_nominal"] += int(max(nom1,nom2) <= .03)
        robust = max(rob1, rob2) <= .03
        row["n_robust"] += int(robust)
        selected.append(dict(galaxy=host["galaxy"], a=radii[0], b=radii[1], c=radii[2], d=radii[3],
                             circular_beam_limit_arcsec=beam_limit, nominal_dex=max(nom1,nom2),
                             mass_box_dex=max(rob1,rob2), robust=int(robust),
                             star_scale=coefficients[0], atom_scale=coefficients[1],
                             mol_scale=coefficients[2], witness_dex=deviation))
    if nominal_beam:
        assert row["n_robust"] <= row["n_nominal"] == inspected <= row["n_geometric"]
    else:
        assert row["n_robust"] <= row["n_nominal"] <= row["n_possible"] <= inspected == row["n_geometric"]
    return row, selected


def main(inputs, output, nominal_beam=False):
    check_kernel()
    synthetic = np.eye(3)[[0,1,0,1]][None,:,:]
    assert common_weights(synthetic, ((0,1),(2,3))) is not None
    synthetic[:,3] *= 2
    assert common_weights(synthetic, ((0,1),(2,3))) is None
    hosts = read_csv(inputs/"sources.csv")
    profiles = read_csv(inputs/"annuli.csv")
    counts, matches = [], []
    for host, prior in zip(hosts, membership(hosts)):
        profile = [r for r in profiles if r["galaxy"] == host["galaxy"]]
        assert len(profile) == int(host["n_annuli"])
        row, candidates = scan(host, profile, prior, nominal_beam=nominal_beam)
        counts.append(row)
        matches.extend(candidates)
    write_csv(output/"counts.csv", counts)
    if matches:
        write_csv(output/"matches.csv", matches)
    else:
        (output/"matches.csv").write_text("galaxy,a,b,c,d,circular_beam_limit_arcsec,nominal_dex,mass_box_dex,robust,star_scale,atom_scale,mol_scale,witness_dex\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--nominal-beam", action="store_true", help="Find all nominal matches at any beam width")
    args = parser.parse_args()
    main(args.inputs, args.output, args.nominal_beam)
