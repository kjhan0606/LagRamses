"""Pair the DDO 154 SPARC speed errors across alternative radius assignments."""
import csv
import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np

from ddo154_reference_grid import TRIPLETS, contrast
from ngc2403_radial_contrast import contrast_weights

EPS = 1.e-10


def coefficients(radii):
    # The three weights annihilate log radius, leaving a linear form in log V.
    return np.stack([2*contrast_weights(np.log10(r),1)[1][0] for r in radii])


def joint(q,n,velocity,error,weights):
    """Maximize both signed distances to the model midpoints in the maximin sense."""
    if (not all(np.isfinite(x).all() for x in (q,n,velocity,error,weights))
            or np.any(velocity<=error) or np.any(error<0)):
        raise ValueError("Invalid predictions or speed bounds")
    if np.any(abs(q-n)<=EPS):
        return {"status":"indistinguishable_predictions"}
    bounds = np.log10([velocity-error,velocity+error])
    vertices = np.array(list(product(*bounds.T)))
    result = {}
    for direction in product((1,-1),repeat=2):
        name = "_".join("Q" if d==1 else "N" for d in direction)
        sign = np.sign(q-n)*direction
        def margins(x):
            return (x@weights.T-(q+n)/2)*sign
        # On either side of equal margins the objective is affine.
        # Every new vertex is on a box edge cut by the equality plane.
        diff = margins(vertices)@np.array([1.,-1.])
        candidates = list(vertices)
        for i,a in enumerate(vertices):
            for bit in (1,2,4):
                j = i ^ bit
                if i<j and diff[i]*diff[j]<0:
                    candidates.append(a+(vertices[j]-a)*(diff[i]/(diff[i]-diff[j])))
        candidates = np.asarray(candidates)
        score = margins(candidates).min(axis=1)
        k = score.argmax()
        result[name] = dict(max_common_margin_dex=float(score[k]),
                            feasible=bool(score[k]>EPS),speed_kms=(10**candidates[k]).tolist())
    return dict(status="paired",patterns=result)


def observations(inputs):
    def digest(name):
        return hashlib.sha256((inputs/name).read_bytes()).hexdigest()
    main = json.loads((inputs/"uncertainty.json").read_text())
    things = json.loads((inputs/"things.json").read_text())
    if (things["inputs_sha256"]["summary.json"]!=digest("uncertainty.json")
            or main["inputs_sha256"]["photometric_nfw"]!=digest("halo.json")
            or main["inputs_sha256"]["original_angles"]!=digest("angles.csv")):
        raise ValueError("Unmatched DDO 154 archives")
    angles,v,e = np.loadtxt(inputs/"angles.csv",delimiter=",",skiprows=1).T
    use = np.isin(angles,[120,240,360])
    np.testing.assert_array_equal(angles[use],[120,240,360])
    records = {}
    for label,r in TRIPLETS.items():
        key = "original_angles" if label=="angular" else label
        entries = dict(main["observational_contrasts"][key],THINGS=things["feature_contrasts"][key]["THINGS"])
        np.testing.assert_array_equal(entries["SPARC"]["sampled_speed_km_s"],v[use])
        for row in entries.values():
            np.testing.assert_allclose(row["radius_kpc"],r,rtol=0.,atol=1.e-10)
            value = contrast(r,np.asarray(row["sampled_speed_km_s"]))
            lo,hi = row["ringwise_error_box_dex"]
            if not lo<=value<=hi or abs(value-row["contrast_dex"])>EPS:
                raise ValueError("Inconsistent observed curvature")
        records[label] = entries
    return records,v[use],e[use]


def run(folder):
    obs,v,e = observations(folder/"inputs")
    w = coefficients(TRIPLETS.values())
    grouped = {}
    keys = ("gas_height_kpc","box_kpc","mesh","anchor","stellar_offset","c_offset")
    with (folder/"gaps.csv").open() as stream:
        for row in csv.DictReader(stream):
            pair = grouped.setdefault(tuple(row[k] for k in keys),{})
            label = row["triplet"]
            if label in pair or label not in obs:
                raise ValueError("Invalid or duplicate radius assignment")
            pair[label] = float(row["qumond_dex"]),float(row["nfw_dex"])
    if len(grouped)!=144 or any(len(pair)!=2 for pair in grouped.values()):
        raise ValueError("Incomplete force pairs")
    report = []
    for identity,pair in grouped.items():
        q,n = np.array([pair[k] for k in TRIPLETS]).T
        item = dict(zip(keys,identity))
        item["sparc_joint"] = joint(q,n,v,e,w)
        for label,(a,b) in pair.items():
            item[label] = {}
            for tracer,row in obs[label].items():
                # Positive advantage means a smaller absolute QUMOND residual.
                def advantage(x):
                    return abs(b-x)-abs(a-x)
                item[label][tracer] = dict(advantage_dex=advantage(row["contrast_dex"]),
                    range_dex=sorted(map(advantage,row["ringwise_error_box_dex"])))
        report.append(item)
    with (folder/"radius_pairs.json").open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)


if __name__=="__main__":
    run(Path.cwd())
