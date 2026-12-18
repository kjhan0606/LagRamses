"""Audit the IC 1954 shape forecast using correlated second differences."""
import csv
import json
import sys
from itertools import product
from pathlib import Path

import numpy as np

from ddo52_fixed_field import M_PER_KPC, dc14_dm_v2, dm_v2, halo_parameters

root = Path(sys.argv[1])
info = json.loads((root/"report.json").read_text())
forecast = json.loads(Path(sys.argv[2]).read_text())
r = np.linspace(*np.array(info["radii_kpc"])[[0,2]], 5)
angles = np.arange(40, 105, 16)
fields = {}
with (root/"radial_samples.csv").open() as stream:
    for row in csv.DictReader(stream):
        if int(row["radius_arcsec"]) not in angles or not int(row["covered"]):
            continue
        if not 1 <= int(row["pair"]) <= 9:
            continue
        key = row["origin"], row["geometry"], int(row["mesh"]), float(row["co_factor"]), row["model"]
        values = fields.setdefault(key, np.full((5,9,2), np.nan))
        values[(int(row["radius_arcsec"])-40)//16, int(row["pair"])-1] = float(row["plus_ms2"]), float(row["minus_ms2"])
assert len(fields) == 40
v2 = {k:v.mean(axis=(1,2))*r*M_PER_KPC/1e6 for k,v in fields.items()}
assert all((v > 0).all() for v in v2.values())


def profiles(a, b, model, offsets):
    mass = info["stellar_msun"]
    pars = halo_parameters(mass, *offsets)
    halo = dm_v2(r, *pars) if model == "nfw" else dc14_dm_v2(r, mass, *pars)[0]
    return np.sqrt(v2[(*a, "qumond")]), np.sqrt(v2[(*b, "newton")] + halo)


def distance(x, n, rho):
    ix = np.arange(5) if n == 5 else np.arange(0,5,2)
    cov = rho**abs(np.subtract.outer(ix, ix))
    h = np.diff(np.eye(n), n=2, axis=0)
    signal = h @ x[ix]
    return np.sqrt(signal @ np.linalg.solve(h @ cov @ h.T, signal))


checks = []
assert len(forecast["rows"]) == 32
for row in forecast["rows"]:
    a, b = row["q_source"], row["halo_source"]
    rho = row["adjacent_correlation"]
    p = row["halo_offsets_dex"]
    assert abs(p[0]) <= .15 and abs(p[1]) <= .11
    q, h = profiles(a, b, row["halo"], p)
    d3, d5 = [distance(q-h, n, rho) for n in (3,5)]
    assert d3 <= d5 + 1e-10
    np.testing.assert_allclose(d3 if row["rings"] == 3 else d5, row["feasible_distance_kms"], atol=1e-10, rtol=0)
    assert row["feasible_distance_kms"] <= row["grid_distance_kms"] + 1e-10
    checks.append(dict(family=row["halo"], scope=row["scope"], fitted_rings=row["rings"],
                       rho=rho, distance_three=d3, distance_five=d5))

# Same physical inputs and halo on two grids. Changes are not error bars.
resolution = []
nominal = sorted({key[:2] for key in v2})
assert len(nominal) == 4
for geo, model, rho, n in product(nominal, ("nfw","dc14"), (0.,.5), (3,5)):
    cases = []
    for p in product((-.15,0.,.15), (-.11,0.,.11)):
        (q0,h0), (q1,h1) = [profiles((*geo,m,1.), (*geo,m,1.), model, p) for m in (256,512)]
        coarse = distance(q0-h0, n, rho)
        fine = distance(q1-h1, n, rho)
        shift = distance(q1-q0, n, rho) + distance(h1-h0, n, rho)
        assert abs(coarse-fine) <= shift+1e-10
        cases.append((fine,shift,fine-shift))
    resolution.append(dict(geometry=geo, halo=model, rho=rho, rings=n,
                           smallest_distance=min(x[0] for x in cases), largest_shift=max(x[1] for x in cases),
                           smallest_margin=min(x[2] for x in cases)))
print(json.dumps(dict(checks=checks, nominal_resolution=resolution), indent=2, allow_nan=False))
