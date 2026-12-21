#!/bin/bash
#SBATCH --job-name=rar-zoom-uniform
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_uniform_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_uniform_overlap_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
out=$base/zoom_uniform_overlap_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
echo "$rev" >revision.txt
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/zoom_uniform_overlap.sbatch")
srun /usr/bin/python3 -I -B - <<'PY'
import csv
import gzip
import json
import math
from pathlib import Path
import subprocess

base = Path("/gpfs/kjhan/RAR_QUMOND/analysis")
data = []
for group, origin, moment in (("g434",1803870,1802012),("g451",1803876,1802002),("g470",1803877,1802003)):
    ids = base / f"{group}_gas_origins_{origin}"
    stats = base / f"{group}_trace_ic_models_{moment}"
    assert (ids/"COMPLETE").read_text().strip() == f"{group} GAS_ORIGINS_VERIFIED"
    assert (stats/"COMPLETE").read_text().strip() == f"{group} models TRACE_IC_VERIFIED"
    for path in (ids, stats):
        subprocess.run(["sha256sum", "--strict", "--status", "-c", "artifacts.sha256"], cwd=path, check=True)
    summary = json.loads((ids/"summary.json").read_text())
    report = json.loads((stats/"report.json").read_text())
    assert summary["seed"] == report["seed"] and summary["epoch_redshift"] == report["z"] == 99
    assert report["right"] == "QUMOND baryons"
    assert report["level_12"]["cells"] == summary["r3_cells"]*4096
    with gzip.open(ids/"origins.csv.gz", "rt") as f:
        rows = list(csv.DictReader(f))
    n = len(rows)
    assert n == summary["r3_cells"]
    l, q = ([float(r[key+"_mass_over_box_baryons"]) for r in rows] for key in ("lcdm","qumond"))
    total_l, total_q = math.fsum(l), math.fsum(q)
    # Parent masses supply an independent test with a directly calculated uniform control.
    uniform = math.fsum(min(m/total_l, 1/n) for m in l)
    paired = math.fsum(min(a/total_l, b/total_q) for a,b in zip(l,q))
    assert math.isclose(paired,summary["common_normalized_weight_level8"],abs_tol=1.e-14,rel_tol=0)
    result = dict(group=group, parent_paired_minus_uniform=paired-uniform)
    for level in (8,12):
        moments = report[f"level_{level}"]["density_contrast"]
        mean, = moments["mean_right"]
        sigma = moments["about_trace_mean"]["rms_right"]
        bound = 0.5*sigma/(1+mean)
        result[f"level{level}_absolute_bound"] = bound
        assert 0 < bound and 1+mean > 0
    assert abs(paired-uniform) <= result["level8_absolute_bound"] + 1.e-14
    qmean, = report["level_12"]["density_contrast"]["mean_right"]
    assert math.isclose(total_q, report["level_12"]["cells"]*(1+qmean)/8**12, rel_tol=1.e-13)
    data.append(result)
Path("summary.json").write_text(json.dumps(data,indent=2,allow_nan=False)+"\n")
PY
sha256sum "$base"/{g434_gas_origins_1803870,g451_gas_origins_1803876,g470_gas_origins_1803877,g434_trace_ic_models_1802012,g451_trace_ic_models_1802002,g470_trace_ic_models_1802003}/artifacts.sha256 >inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt summary.json >artifacts.sha256
echo UNIFORM_OVERLAP_BOUND_VERIFIED >COMPLETE
