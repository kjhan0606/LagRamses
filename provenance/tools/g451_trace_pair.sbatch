#!/bin/bash
#SBATCH --job-name=rar-g451-trace-ic-pair
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --nice=100
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_trace_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_trace_pair_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 1 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
source_file(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(source_file tools/g451_trace_pair.sbatch)
seed=$base/initial_conditions/g451_l13_ic_pair_1912083
out=$base/analysis/g451_trace_pair_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
printf '%s\n' "$rev" >revision.txt
printf '%s\n' 'Read G451 z=99 input fields only. No simulation, snapshots or backups.' >policy.txt
cp "$0" job.sbatch
for tool in lcdm_g434_trace_density zoom_trace_ic test_zoom_trace_ic; do
    source_file "tools/$tool.py" >"$tool.py"
done
for job in 1913664 1913665; do
    source_file "results/g451_shared_ic_fields_$job/comparison.json" >"reference_$job.json"
done
(
    cd "$seed"
    grep -Fxq G451_L13_IC_PAIR_VERIFIED COMPLETE
    cmp artifacts.sha256 <(source_file results/g451_l13_ic_pair_1912083/artifacts.sha256)
    sha256sum --strict --status -c artifacts.sha256
    sha256sum --strict --status -c inputs.sha256
    for field in {l,q}/ics/level_{012,013}/ic_{refmap,deltab,velbx,velby,velbz}; do
        awk -v f="$field" '$2==f{print; n++}END{if(n!=1)exit 1}' fields.sha256
    done >"$out/selected.sha256"
    sha256sum --strict --status -c "$out/selected.sha256"
    sha256sum artifacts.sha256 inputs.sha256 points.txt regions.json {l,q}/music.conf_log.txt >"$out/parents.sha256"
)
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
"$py" -sB test_zoom_trace_ic.py >tests.log 2>&1
"$py" -sB - "$seed" <<'PY'
from pathlib import Path
import json, math, re, sys
import numpy as np
from zoom_trace_ic import measure

seed = Path(sys.argv[1])
report = measure(seed, "g451", "models", levels=(12, 13))
report["music"] = {}
for branch, side, job in (("l", "left", 1913664), ("q", "right", 1913665)):
    ref = json.loads(Path(f"reference_{job}.json").read_text())
    if ref["model"] != branch or Path(ref["candidate"]) != seed or ref["compared_level"] != 12:
        raise ValueError("Wrong L12 comparison")
    for name, fields in (("density_contrast", ["ic_deltab"]),
                         ("peculiar_velocity_kms", ["ic_velb"+d for d in "xyz"])):
        data = report["level_12"][name]
        items = [ref["fields"][k] for k in fields]
        np.testing.assert_allclose(data["mean_"+side], [r["candidate_mean"] for r in items],
                                   rtol=1.e-10, atol=1.e-14)
        np.testing.assert_allclose(data["about_trace_mean"]["rms_"+side],
                                   math.hypot(*(r["candidate_rms_about_mean"] for r in items)),
                                   rtol=1.e-8, atol=0)
    log = (seed/branch/"music.conf_log.txt").read_text()
    report["music"][branch] = {}
    for key in ("pnorm", "vfact"):
        value, = re.findall(rf"cosmology/{key}\s*=\s*(\S+)", log)
        if not math.isfinite(float(value)) or float(value) <= 0:
            raise ValueError(key)
        report["music"][branch][key] = float(value)
for level in (12, 13):
    if report[f"level_{level}"]["cells"] != 2015*8**(level-8):
        raise ValueError("Changed trace size")
Path("report.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
PY
(cd "$seed"; sha256sum --strict --status -c "$out/parents.sha256" "$out/selected.sha256")
sha256sum job.sbatch revision.txt policy.txt *.py reference_*.json tests.log \
    parents.sha256 selected.sha256 report.json >artifacts.sha256
echo G451_Z99_TRACE_PAIR_VERIFIED >COMPLETE
