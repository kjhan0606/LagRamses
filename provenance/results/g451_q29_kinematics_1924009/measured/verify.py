"""Check the saved z=29 ring profiles without opening the simulation arrays."""
import csv
import hashlib
import json
import math
from pathlib import Path

if not __debug__:
    raise SystemExit("Run with assertions enabled")
here = Path(__file__).resolve().parent
for line in (here/"artifacts.sha256").read_text().splitlines():
    sha, file = line.split()
    assert hashlib.sha256((here/file).read_bytes()).hexdigest() == sha
x = json.loads((here/"kinematics.json").read_text())
writer = json.loads((here.parents[1]/"g451_z29_q_1913546/summary.json").read_text())
assert x["writer"] == 1913546 and x["model"] == "q" and x["azimuths"] == 64
assert x["state"]["step"] == writer["step"] == 959
assert all(writer[k] == v == 0 for k, v in x["inventory"].items())
criteria = x["stellar_conditions"]
assert criteria["peak_species_nh_cm3"] == writer["peak_tagged_hydrogen_cm3"]
assert criteria["tagged_cuts"]["all_cuts"] == criteria["tagged_cuts"]["dense"] == 0
assert criteria["finest_tagged_level"] == 12 and criteria["required_level"] == 20
assert sum(criteria["tagged_by_level"].values()) == writer["tagged_leaves"]
assert math.isclose(criteria["peak_sf_nh_cm3"]/criteria["nbar_cm3"], criteria["peak_over_mean"])
pairs = x["comparison_z29"]
assert set(pairs) == {"tag", "full", "intersection"}
positions = {}
for site, comparison in pairs.items():
    assert comparison["previous_position"]["profile"]["xyz_box"] == x["reference_z39"][site]["profile"]["xyz_box"]
    assert comparison["new_peak"]["profile"]["xyz_box"] == x["state"]["peaks"][site]["xyz_box"]
    for name in ("new_peak", "previous_position"):
        frame = comparison[name]
        assert frame["status"] == "measured" and frame["proper"]["intervals"] == []
        coord = tuple(frame["profile"]["xyz_box"])
        assert positions.setdefault(coord, (site, name, frame))[2] == frame
assert len(positions) == 5
rows = []
for site, name, frame in positions.values():
    rings = frame["profile"]["rings"]
    assert [r["r_kpc"] for r in rings] == [.25, .5, 1., 2., 4., 8.]
    for r, sample in zip(rings, frame["proper"]["samples"], strict=True):
        radius = r["r_kpc"]
        h = radius * frame["hubble_kms_per_kpc"]
        mean = r["vr_kms"] + h
        rms = math.sqrt(r["vr_rms_kms"]**2 + 2*h*r["vr_kms"] + h*h)
        assert math.isclose(mean, sample["vr_mean_proper_kms"], rel_tol=1e-12)
        assert math.isclose(rms, sample["vr_rms_kms"], rel_tol=1e-12)
        if r["centre_hits"] or radius < 2*r["max_cell_kpc"]:
            continue
        assert r["nonpositive_inward_samples"] == 64 and r["inward_m_s2"] < 0
        assert abs(r["vphi_kms"]) <= max(rms, r["sigma_phi_kms"]) and sample["direction"] == 0
        rows.append([site, name, radius, r["vphi_kms"], r["sigma_phi_kms"], r["vr_kms"], h,
                     mean, rms, r["inward_m_s2"], r["nonpositive_inward_samples"]])
assert len(rows) == 19
assert max(abs(row[3])/row[4] for row in rows) < 0.020
assert all(row[5] > 0 for row in rows)
import sys
out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow("site centre radius_kpc vphi_kms sigma_phi_kms vr_pec_kms HR_kms vr_proper_kms vr_rms_proper_kms median_inward_m_s2 nonpositive_of_64".split())
out.writerows(rows)
