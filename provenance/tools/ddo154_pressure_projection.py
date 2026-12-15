"""Conditional separation of two fixed bends after removing common log pressure amplitude."""
import csv
import json
from pathlib import Path

import numpy as np

data = json.loads(Path("profile.json").read_text())
w = np.array(data["weights"])
obs = data["observations"]
r = np.array(data["field_radii_kpc"])[data["scored_indices"]]
rot, circ = [np.array(obs[k]["speed_kms"]) for k in ("rotation_fixed_cov", "circular")]
delta = 2*np.log10(circ/rot)
p = w @ delta
if np.linalg.norm(p) < 1e-10 or np.linalg.matrix_rank(w) != 2:
    raise ValueError("Pressure direction or pair basis degenerate")
u = np.array([p[1], -p[0]]) / np.linalg.norm(p)
a = u @ w
y = a @ np.log10(circ**2/r)
np.testing.assert_allclose([a.sum(), a@delta, y-a@np.log10(rot**2/r)], 0, atol=1e-13)
# Exact extrema if each ring independently interpolates from rotation to circular.
extent = np.abs(a*delta).sum()/2
grids = {(s["height_kpc"],s["box_kpc"],s["mesh"]):s for s in data["settings"]}
gaps = {}
with open("terms.csv") as source:
    for row in csv.DictReader(source):
        if not row["case"].startswith("DDO154_"):
            continue
        _, pair, height, test = row["case"].split("_",3)
        old, new = {"250to125":((64,256),(64,512)), "125to62.5":((64,512),(64,1024)),
                    "box64to128_at125":((64,512),(128,1024))}[test]
        for grid, field in [(old,"old_gap"),(new,"new_gap")]:
            key = (float(height[1:]),*grid,row["anchor"],float(row["stellar_offset"]),float(row["c_offset"]))
            v = gaps.setdefault(key, np.full(2,np.nan))
            i = int(pair[-1])-1
            if np.isfinite(v[i]):
                np.testing.assert_allclose(v[i],float(row[field]),atol=1e-14,rtol=0)
            v[i] = float(row[field])
if len(gaps)!=144 or not np.isfinite(list(gaps.values())).all():
    raise ValueError("Incomplete paired grid")
summary = dict(pressure_dex=p.tolist(), weights=a.tolist(), observed_dex=y, radial_half_range_dex=extent)
with open("projection.csv","x") as out:
    writer = csv.writer(out,lineterminator="\n")
    writer.writerow("height box mesh anchor stellar_offset c_offset covariance joint_distance retained_distance signed_gap_dex q_minus_obs_dex n_minus_obs_dex".split())
    for label, cov in obs["circular"]["cov_dex2"].items():
        c = w @ np.array(cov) @ w.T
        sigma = np.sqrt(u@c@u)
        chol = np.linalg.cholesky(c)
        z = np.linalg.solve(chol,p)
        records = []
        for key, gap in sorted(gaps.items()):
            q = np.array(grids[key[:3]]["qumond_kms"])[data["scored_indices"]]
            residual = a@np.log10(q**2/r)-y
            d = np.linalg.solve(chol,gap)
            kept = abs(u@gap)/sigma
            np.testing.assert_allclose(kept,np.linalg.norm(d-z*(z@d)/(z@z)),atol=1e-12,rtol=0)
            writer.writerow([*key,label,np.linalg.norm(d),kept,u@gap,residual,residual-u@gap])
            records.append([np.linalg.norm(d),kept,kept/np.linalg.norm(d)])
        summary[label] = dict(sigma_dex=sigma, ranges=np.array([np.min(records,0),np.max(records,0)]).tolist())
print(json.dumps(summary,indent=2,allow_nan=False))
