"""DDO 154 pilot. Signed deviations from interpolation in physical acceleration."""
import csv
import json
from itertools import product
from pathlib import Path

import numpy as np

# Ring fields are medians, evaluated on the same physical radii in each solve.
fields = json.loads(Path("ring_fields.json").read_text())
params = json.loads(Path("halo.json").read_text())
grids = [(64, 256), (64, 512), (64, 1024), (128, 1024)]
heights = [0.20, 0.65]
angles = np.arange(60, 391, 30)
r = angles * (4040 * np.pi / 648000)
scale = 1e18 / (3.0856775814913673e19 * r)  # (km/s)^2 to 10^-12 m/s^2
A = {}
for f in fields:
    np.testing.assert_allclose(f["radii_kpc"], r, atol=1e-12, rtol=0)
    v = np.array([f["baryon_kms"], f["qumond_kms"]])
    assert np.all(np.isfinite(v) & (v > 0))
    A[f["height_kpc"], (f["box_kpc"], f["mesh"])] = v**2 * scale
assert set(A) == set(product(heights, grids)) and len(fields) == 8

# Fixed pairs from the log-acceleration pilot. Use physical linear interpolation here.
H = np.zeros((10, 12))
for i in range(10):
    w = (r[i+1]-r[i]) / (r[i+2]-r[i])
    H[i, i:i+3] = [w-1, 1, -w]
pairs = [(3, 6), (4, 7)]
P = np.array([H[j-1]-H[i-1] for i, j in pairs])
offsets = [[np.log10(b[j]/b[i]) for b, _ in A.values()] for i, j in pairs]
assert np.max(np.abs(offsets)) <= 0.05
assert (angles[np.asarray(pairs)] == [[150, 240], [180, 270]]).all()
# The last diagnostic discards smooth terms up to cubic order over all 12 rings.
designs = dict(matched=P, all_triplets=H, above_cubic=np.diff(H, n=2, axis=0))
for name, M in designs.items():
    degree = dict(matched=2, all_triplets=1, above_cubic=3)[name]
    np.testing.assert_allclose(M @ np.vander(r/r.max(), degree+1), 0, atol=2e-14)
    assert np.linalg.matrix_rank(M) == len(M)


def enclosed(x):
    return np.log1p(x) - x/(1+x)


def dark_mass(p, radius):
    c = p["c200c"]
    return (1-0.046/0.272)*p["dmo_m200c_msun"]*enclosed(c*radius/p["r200c_kpc"])/enclosed(c)


assert params["distance_mpc"] == 4.04
ref = params["observations"]["SPARC"]
dark = {}
for anchor, group in ref["anchors"].items():
    for p in group:
        key = anchor, p["stellar_offset_dex"], p["concentration_offset_dex"]
        np.testing.assert_allclose(dark_mass(p, 5.92), p["outer_nfw_dark_mass_msun"], rtol=1e-10)
        dark[key] = 4.30091727003628e-6 * dark_mass(p, r) / r * scale
assert len(dark) == 18
table = np.loadtxt("iorio.txt")
assert table.shape == (26, 12) and np.isfinite(table).all()
rows = table[np.isin(table[:, 0], angles)]
np.testing.assert_array_equal(rows[:, 0], angles)
vr, er, drift, vc, ec = rows[:, [2, 3, 4, 6, 7]].T
np.testing.assert_allclose(np.hypot(vr, drift), vc, atol=.008)
assert np.all(np.minimum(er, ec) > 0)

# Propagate correlated normal velocity errors through squared speed.
# Subtract the noise bias. Evaluate the covariance at the tabulated velocities.
# The fixed-error variant changes the measured means only.
measurements = {}
for profile, (v, e, pivot) in dict(circular=(vc, ec, vc), rotation=(vr, er, vr),
                                    rotation_fixed=(vr, ec, vc)).items():
    for corr in ("diagonal", "exponential_1kpc"):
        rho = np.eye(12) if corr == "diagonal" else np.exp(-abs(r[:, None]-r))
        S = rho*np.outer(e, e)
        cov = np.outer(scale, scale)*(4*np.outer(pivot, pivot)*S + 2*S**2)
        obs = (v**2-e**2)*scale
        for design, M in designs.items():
            C = M @ cov @ M.T
            L = np.linalg.cholesky(C)
            T = np.linalg.solve(L, M)
            np.testing.assert_allclose(T @ cov @ T.T, np.eye(len(M)), atol=1e-10)
            measurements[profile, corr, design] = obs, T, C

def norm(x):
    return float(np.linalg.norm(x))

scores = []
contrasts = []
for (profile, corr, design), (obs, T, C) in measurements.items():
    M = designs[design]
    for (height, grid), (b, q) in A.items():
        for key, d in dark.items():
            n = b+d
            dq, dn = norm(T @ (obs-q)), norm(T @ (obs-n))
            scores.append(dict(profile=profile, correlation=corr, design=design, height_kpc=height,
                               box_kpc=grid[0], mesh=grid[1], anchor=key[0], stellar_dex=key[1],
                               concentration_dex=key[2], separation=norm(T @ (q-n)), obs_q=dq,
                               obs_nfw=dn, nfw_minus_q_squared=dn**2-dq**2))
            if design == "matched" and key[1:] == (0, 0):
                for j, pair in enumerate(pairs):
                    contrasts.append(dict(profile=profile, correlation=corr, height_kpc=height,
                                          box_kpc=grid[0], mesh=grid[1], anchor=key[0],
                                          inner_arcsec=angles[pair[0]], outer_arcsec=angles[pair[1]],
                                          obs=M[j]@obs, sigma=np.sqrt(C[j,j]), baryon=M[j]@b,
                                          q=M[j]@q, nfw=M[j]@n, q_minus_nfw=M[j]@(q-n)))


def write_csv(filename, entries):
    with open(filename, "x", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=entries[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(entries)


assert len(scores) == 2592 and len(contrasts) == 192
write_csv("scores.csv", scores)
write_csv("contrasts.csv", contrasts)


def span(x):
    return [float(np.min(x)), float(np.max(x))]


summary = dict(acceleration_unit="1e-12 m/s^2", centers_arcsec=angles[np.array(pairs)].tolist(),
               offsets_dex=list(map(span, offsets)), designs={})
for design, M in designs.items():
    report = {}
    for corr in ("diagonal", "exponential_1kpc"):
        obs, T, C = measurements["circular", corr, design]
        sub = [s for s in scores if s["profile"] == "circular" and s["design"] == design
               and s["correlation"] == corr]
        fine = [s for s in sub if s["box_kpc"] == 64 and s["mesh"] == 1024]
        comparison = dict(separation=span([s["separation"] for s in sub]),
                          fine_separation=span([s["separation"] for s in fine]),
                          fine_nfw_minus_q_squared=span([s["nfw_minus_q_squared"] for s in fine]),
                          max_abs_local_gap_over_error=float(max(np.max(abs(M@(q-b-d))/np.sqrt(np.diag(C)))
                                                                  for b,q in A.values() for d in dark.values())),
                          numerical_changes={})
        if design == "matched":
            comparison.update(covariance=C.tolist(), obs=(M@obs).tolist(),
                              pressure_shift=(M@((vc**2-vr**2)*scale)).tolist())
        for label, i, j in (("250_to_125", 0, 1), ("125_to_62p5", 1, 2), ("box_at_125", 1, 3)):
            changes = []
            for height in heights:
                db, dq = A[height, grids[j]]-A[height, grids[i]]
                changes.append([norm(T@x) for x in (dq, db, dq-db)])
            comparison["numerical_changes"][label] = np.max(changes, axis=0).tolist()
        report[corr] = comparison
    summary["designs"][design] = report

# Inspect the location and sign of model differences on the finest grid.
summary["local"] = []
for i, angle in enumerate(angles[1:-1]):
    row = H[i]
    obs, _, C = measurements["circular", "diagonal", "all_triplets"]
    diffs = [row@(q-b-d) for b,q in A.values() for d in dark.values()]
    summary["local"].append(dict(arcsec=int(angle), observed=row@obs, sigma=np.sqrt(C[i,i]),
                                  gap=span(diffs)))
print(json.dumps(summary, indent=2, allow_nan=False))
