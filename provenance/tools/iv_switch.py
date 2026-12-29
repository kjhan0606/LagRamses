"""Separate evolution at a constant field from the response to a sudden switch."""
import csv
import json
from pathlib import Path
import sys
import numpy as np

from iv_live import R


def load(branch, when):
    with (Path(branch)/(when+".csv")).open() as f:
        rows = list(csv.DictReader(f))
    result = {key:np.array([float(r[key]) for r in rows]) for key in rows[0]}
    np.testing.assert_allclose(result["radius_kpc"], R, rtol=1.e-12, atol=0.)
    assert np.isfinite(list(result.values())).all()
    return result


def main(stage):
    tags = ("weak", "strong", "jump")
    reports, times, summaries = {}, {}, {}
    before, after = {}, {}
    for tag in tags:
        a = json.loads(Path(tag, "report.json").read_text())
        assert a["stage"] == stage and a["model"] == ("weak" if tag == "weak" else "strong")
        assert a["step"] >= 1 and (a["step"] == 1) == (stage == "first")
        assert a["initial_L2" if stage == "first" else "saved_L2"] < (1.e-7 if stage == "first" else .002)
        times[tag] = a["time_myr"]
        reports[tag] = a
        before[tag], after[tag] = load(tag, "initial"), load(tag, "final")
    for key in ("mean_vr_kms", "mean_vz_kms", "vphi_kms", "gbar"):
        np.testing.assert_array_equal(before["weak"][key], before["jump"][key])
    rows = [dict(radius_kpc=r) for r in R]
    for comp, key in (("r", "mean_vr_kms"), ("phi", "vphi_kms"), ("z", "mean_vz_kms")):
        slopes = {}
        for tag in tags:
            change = after[tag][key]-before[tag][key]
            slopes[tag] = change/times[tag]
            for i, row in enumerate(rows):
                row[f"{tag}_{comp}_change_kms"] = change[i]
                row[f"{tag}_{comp}_rate_kms_myr"] = slopes[tag][i]
        response = slopes["jump"]-slopes["weak"]
        assert np.linalg.norm(response)>0
        summaries[comp] = dict(outer3_mean_response_kms_myr=float(response[-3:].mean()),
            outer3_mean_change_difference_kms=float((after["jump"][key]-after["weak"][key])[-3:].mean()),
            response_at_last_ring_kms_myr=float(response[-1]),
            constant_over_response_l2={t:float(np.linalg.norm(slopes[t])/np.linalg.norm(response))
                                       for t in ("weak", "strong")})
        for i, row in enumerate(rows):
            row[f"response_{comp}_kms_myr"] = response[i]
    with open("changes.csv", "x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    out = dict(stage=stage, time_myr=times, components=summaries)
    for epoch in ("initial", "final"):
        out[epoch+"_jump_minus_weak_dex"] = {
            k:reports["jump"][epoch][k]["D_dex"]-reports["weak"][epoch][k]["D_dex"]
            for k in ("gravity", "rotation")}
    Path("summary.json").write_text(json.dumps(out, indent=2, allow_nan=False)+"\n")
    print(json.dumps(out))


if __name__ == "__main__":
    main(sys.argv[1])
