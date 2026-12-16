"""Test the effect of baryonic-acceleration matching at fixed bend geometry."""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment

from ngc7793_bend_data import select
from ngc2403_joint_shape import shape_coordinates
from rar_ring_projection import KPC, nfw
from rar_zoom_equal_gbar import design

ROOT = Path("provenance/results")
PILOT = "rar_ring_projection_1759026/rings.json"


def read(path):
    return json.loads((ROOT/path).read_text())


def key(pair):
    return tuple(pair["inner_kpc"] + pair["outer_kpc"])


def geometry(pair):
    inner, outer = (np.array(pair[name+"_kpc"]) for name in ("inner", "outer"))
    return np.log([np.ptp(inner), np.ptp(outer), outer[1]-inner[1]])


def controls(selected, omitted):
    """Choose one distinct control per matched pair using only the radii and stride."""
    assigned = []
    for stride in sorted({pair["stride"] for pair in selected}):
        primary = [pair for pair in selected if pair["stride"] == stride]
        alternate = [pair for pair in omitted if pair["stride"] == stride]
        if len(alternate) < len(primary):
            return None
        x, y = (np.array(list(map(geometry, group))) for group in (primary, alternate))
        cost = np.linalg.norm(x[:, None]-y[None, :], axis=2)
        i, j = linear_sum_assignment(cost)
        assigned.extend(dict(matched=primary[a], comparison=alternate[b],
                             geometry_distance=float(cost[a, b])) for a, b in zip(i, j, strict=True))
    return assigned


def measure(r, v, err, datasets, selected, omitted, source_rows):
    alternate = controls(selected, omitted)
    w = design(r, selected, balance=True)
    scored = np.any(w != 0, axis=0)
    np.testing.assert_array_equal(r[scored], source_rows["r_kpc"])
    np.testing.assert_allclose(w[:, scored], source_rows["rows"], rtol=0, atol=1.e-13)
    matrices = {"matched": w, "matched_plus_unmatched":
                design(r, sorted(selected+omitted, key=key), balance=True)}
    if alternate is not None:
        matrices["geometry_control"] = design(r, [pair["comparison"] for pair in alternate], balance=True)
    x = np.log10(r)
    trend = np.vander((x-x.mean())/np.ptp(x), 3, increasing=True)
    for matrix in matrices.values():
        np.testing.assert_allclose(matrix@trend, 0., atol=2.e-13)

    sigma = 2*err/(v*np.log(10))
    covariances = {"diagonal": np.diag(sigma**2),
                   "exponential_1kpc": np.outer(sigma,sigma)*np.exp(-abs(r[:,None]-r))}
    records = []
    for covariance, cov in covariances.items():
        factor = np.linalg.cholesky(cov)
        whitening = np.linalg.solve(factor, np.eye(len(r)))
        trend_basis = np.linalg.qr(whitening@trend, mode="complete")[0]
        operators = {
            "shape": trend_basis[:,1:].T@whitening,
            "after_slope": trend_basis[:,2:].T@whitening,
            "after_quadratic": trend_basis[:,3:].T@whitening,
        } | {name: shape_coordinates(matrix, factor) for name, matrix in matrices.items()}
        for setting, b, q in datasets:
            boost = .5 + np.sqrt(.25 + 1.2e-10*KPC*r/(b*1.e6))
            scalar_gap = np.log10(q*q/(b*boost))
            for anchor, calibration in source_rows["photometry"].items():
                halo_gap = nfw(r,b,q,calibration["mass_msun"][1],0.)[0]
                for kind, gap in (("NFW", halo_gap), ("simple_scalar", scalar_gap)):
                    d = {name: float(np.linalg.norm(op@gap)) for name, op in operators.items()}
                    np.testing.assert_array_less(
                        [d[tag] for tag in matrices], d["after_quadratic"]+1.e-11)
                    records.append(dict(covariance=covariance, **setting, anchor=anchor,
                                        comparator=kind, distances=d,
                                        ranks={name:len(op) for name,op in operators.items()}))
    return dict(matched=selected, omitted_pairs=len(omitted), geometry_control=alternate,
                ring_count=len(r), records=records)


def main():
    pilot = read(PILOT)
    ng, = [g for g in pilot if g["galaxy"] == "NGC7793"]
    ng_fields = np.genfromtxt(ROOT/"rar_p1_stellar_1760923/compiled_resolution_radii.csv",
                              delimiter=",", names=True)
    rows = read("ngc7793_rotation_provenance_20261202/summary.json")["crosswalk"]
    rows = sorted((row for row in rows if row["used_in_compiled_pilot"]),
                  key=lambda row: row["sparc_radius_kpc"])
    r = ng_fields["radius_kpc"]
    np.testing.assert_array_equal(r, [row["sparc_radius_kpc"] for row in rows])
    b = ng_fields["gbar_512_m_s2"]*r*KPC/1.e6
    q = ng_fields["vqumond_512_km_s"]
    matched = read("ngc7793_bend_data_1749720/bends.json")["scan"][1]["pairs"]
    candidates = select(r, b, [row["source"] for row in rows])
    tracer = matched[0]["tracer"]
    chosen = [p for p in candidates if p["tracer"] == tracer and abs(p["offset_dex"]) <= .05]
    assert list(map(key, chosen)) == list(map(key, matched))
    keep = np.array([row["source"] == tracer for row in rows])
    np.testing.assert_array_equal(np.flatnonzero(keep), np.arange(keep.sum()))
    errors = np.array([row["shared_quoted_error_km_s"] for row in rows])
    omitted = [p for p in candidates if p["tracer"] == tracer and abs(p["offset_dex"]) > .05]
    result = {"NGC7793_Halpha": measure(
        r[keep], ng_fields["vobs_km_s"][keep], errors[keep],
        [({}, b[keep], q[keep])], chosen, omitted, ng)}

    dd = read("ddo154_force_grid_1749741/profile.json")
    r = np.array(dd["field_radii_kpc"])
    angles, v, err = np.loadtxt(ROOT/"ddo154_littlethings_inputs_20261202/cb1989_table6.csv",
                               delimiter=",", skiprows=1).T
    keep = angles*4040*np.pi/648000 >= 1
    np.testing.assert_array_equal(r, (angles*4040*np.pi/648000)[keep])
    matched = read("ddo154_force_grid_1749719/bends.json")["common"][1]["common_pairs"]
    datasets = []
    eligible, omitted = [], []
    for item in dd["settings"]:
        b, q = np.array(item["baryon_kms"])**2, np.array(item["qumond_kms"])
        datasets.append(({k:item[k] for k in ("height_kpc","box_kpc","mesh")}, b, q))
        pairs = select(r, b, ["CB1989"]*len(r))
        eligible.append({key(p):p for p in pairs if abs(p["offset_dex"]) <= .05})
        omitted.append({key(p):p for p in pairs if abs(p["offset_dex"]) > .05})
    assert set(map(key, matched)) == set.intersection(*(set(d) for d in eligible))
    controls_keys = sorted(set.intersection(*(set(d) for d in omitted)))
    definition = next(g for g in pilot if g["galaxy"] == "DDO154" and g["tracer"] == "cb1989")
    result["DDO154_CB1989"] = measure(r, v[keep], err[keep], datasets, matched,
                                    [omitted[0][k] for k in controls_keys], definition)
    # Circular-speed uncertainties exist on the seven original rings.
    inner = np.array(dd["scored_indices"])
    allowed = set(r[inner])
    control_keys = [k for k in controls_keys if set(k) <= allowed]
    definition = next(g for g in pilot if g["galaxy"] == "DDO154" and g["tracer"] == "circular")
    result["DDO154_Iorio"] = measure(
        r[inner], np.array(definition["speed_kms"]), np.array(definition["sigma_kms"]),
        [(setting,b[inner],q[inner]) for setting,b,q in datasets], matched,
        [omitted[0][k] for k in control_keys], definition)
    with Path("results.json").open("x") as fp:
        json.dump(result, fp, indent=2, allow_nan=False)
        fp.write("\n")


if __name__ == "__main__":
    main()
