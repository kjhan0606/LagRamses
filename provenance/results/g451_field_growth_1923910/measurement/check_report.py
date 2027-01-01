"""Verify the published G451 moment sums and stepwise changes without loading snapshots."""
import csv
import hashlib
import json
import math
from pathlib import Path

root = Path(__file__).resolve().parent


def require(test, name):
    if not test:
        raise ValueError(name)


def same(x, y):
    require(math.isclose(x, y, rel_tol=2e-12, abs_tol=0.), (x, y))


for name in ("artifacts.sha256", "inputs.sha256"):
    for item in (root/name).read_text().splitlines():
        digest, path = item.split(maxsplit=1)
        require(hashlib.sha256((root/path).read_bytes()).hexdigest() == digest, path)
with (root/"accounting.psv").open() as stream:
    row, = csv.DictReader(stream, delimiter="|")
require((row["JobID"], row["State"], row["ExitCode"]) == ("1923910", "COMPLETED", "0:0"), "Slurm")
d = json.loads((root/"report.json").read_text())
first, last = (d["matched"][key] for key in ("step621", "z39"))
for pair in (first, last):
    same(pair["l"]["aexp"], pair["q"]["aexp"])
    for name, r in pair.items():
        require(r["negative_mass_fraction"] == 0. and r["volume"]["weight"] == 1., "weights")
        for region in ("volume", "tracer"):
            stats = r[region]
            same(math.hypot(*stats["mean_vector_m_s2"], stats["rms_about_mean_m_s2"]),
                 stats["rms_m_s2"])
    print("z %.6f   Q/L tracer dispersion %.8g" %
          (1/pair["l"]["aexp"] - 1, pair["q"]["tracer"]["rms_about_mean_m_s2"] /
           pair["l"]["tracer"]["rms_about_mean_m_s2"]))
for model in "lq":
    same(first[model]["tracer"]["weight"], last[model]["tracer"]["weight"])
    for region in ("volume", "tracer"):
        for key in ("rms_m_s2", "rms_about_mean_m_s2"):
            ratio = last[model][region][key] / first[model][region][key]
            same(ratio, d[f"{model}_z39_over_z48"][region][key])
            if (region == "tracer") == (key == "rms_about_mean_m_s2"):
                print(f"{model} {region} {key}  {100*(ratio-1):+.6f}%")
a, b = d["history"]
same(first["q"]["volume"]["rms_m_s2"], a["initial_rms_m_s2"])
same(last["q"]["volume"]["rms_m_s2"], a["final_rms_m_s2"])
same(a["final_rms_m_s2"], b["initial_rms_m_s2"])
for segment, (start, end) in zip((a, b), ((621,779),(779,892))):
    with (root/f"steps_{start}_{end}.csv").open() as stream:
        rows = list(csv.DictReader(stream))
    require([int(r["end_step"]) for r in rows] == list(range(start+1,end+1)), "step order")
    require(len(rows) == segment["updates"], "counts")
    previous = float(rows[0]["start_code"])
    aprev = 1/(1+segment["start_z"])
    names = ("dln_proper_evolution", "dln_regrid", "dln_refresh")
    for r in rows:
        same(float(r["start_code"]), previous)
        f = [float(r[k]) for k in ("start_code", "evolved_code", "regridded_code", "final_code")]
        anow = float(r["a"])
        require(anow > aprev, "clock")
        ratios = (f[1]/f[0]*(aprev/anow)**3, f[2]/f[1], f[3]/f[2])
        for key, expected in zip(names, ratios):
            same(math.exp(float(r[key])), expected)
        previous, aprev = f[-1], anow
    same(1/aprev-1, segment["end_z"])
    changes = []
    for category, field in zip(("evolution","regrid","refresh"), names):
        values = [float(r[field]) for r in rows]
        changes.append(math.fsum(values))
        same(changes[-1], segment[category]["log_ratio"])
        same(math.fsum(map(abs, values)), segment[category]["sum_absolute_log_changes"])
    ratio = segment["final_rms_m_s2"]/segment["initial_rms_m_s2"]
    same(math.exp(math.fsum(changes)), ratio)
    same(ratio, segment["proper_acceleration_ratio"])
    print(f"{len(rows)} updates   physical rms {100*(ratio-1):+.6f}%   "
          f"sum |dln regrid| {segment['regrid']['sum_absolute_log_changes']:.6g}")
