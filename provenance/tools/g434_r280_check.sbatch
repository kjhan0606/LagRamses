#!/bin/bash
#SBATCH --job-name=rar-g434-r280-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_r280_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_r280_check_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_r280_check.sbatch)
root=$base/analysis/g434_r280_check_$SLURM_JOB_ID
mkdir "$root";cd "$root"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
audit=$base/analysis/g434_patch_audit_1797421
cmp "$audit/artifacts.sha256" <(show results/g434_patch_audit_1797421/artifacts.sha256)
(cd "$audit";grep -Fxq 'G434_POST_REGRID_AUDIT_VERIFIED expansion 1796115' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 sources.sha256)
test "$(df -Pk .|awk 'NR==2{print $4}')" -gt 65536
echo 'Read-only control, no evolution or snapshots. Budget 64 MiB.' >policy.txt
show tools/g434_resume_compare.py >compare.py
ln -s "$audit"/{check.py,g434_qwork.py,tests} .
sha256sum revision.txt job.sbatch policy.txt compare.py "$audit/artifacts.sha256" >inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB - "$audit" >control.json <<'PY'
import json, sys
from pathlib import Path
from copy import deepcopy
sys.path.insert(0,str(Path.cwd()))
from compare import read_run, compare
ref = read_run(Path(sys.argv[1]), False)
report = compare(ref,ref)
assert report["force_rms_max_fraction"] == report["mass_max_fraction"] == report["energy_max_fraction"] == 0
assert all(not any(r["transported"].values()) for r in report["steps"])
trial = deepcopy(ref)
key = min(trial["cells"])
trial["cells"][key][-1] *= 1.001
assert compare(ref,trial)["steps"][0]["transported"]["thermal_max_fraction"] >= .001
trial["flags"][280,2] = (0,0,-1)
try:
    compare(ref,trial)
except AssertionError as e:
    assert str(e) == "flags"
else:
    raise AssertionError("Missed lost history")
print(json.dumps(dict(control=report,thermal_perturbation_detected=True,lost_flags_rejected=True),indent=2))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 compare.py control.json >artifacts.sha256
echo G434_RESUME_CONTROL_VERIFIED >COMPLETE
