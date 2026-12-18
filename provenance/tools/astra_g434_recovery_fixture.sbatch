#!/bin/bash
#SBATCH --job-name=rar-g434-rec-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_g434_recovery_fixture_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_g434_recovery_fixture_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_g434_recovery_fixture.sbatch")
out=$base/analysis/astra_g434_recovery_fixture_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/astra_g434_recovery_check.py" > check.py
git -C "$repo" archive adb3e0b9 -- tests/{check_grafic_zoom_reader,check_qumond_cosmo_step}.py provenance/tools/qumond_g434_sources.py | tar xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/kjhan/miniconda3/bin/python
(cd "$base/runs/qumond_g434_sources_1765639";sha256sum --strict --status -c checkpoint.sha256)
"$py" -IsB check.py fixture
"$py" -IsB - <<'PY'
import json,sys
from pathlib import Path
sys.path.insert(0,str(Path.cwd()))
import check
ref=json.loads(Path("reference.json").read_text())
past=json.loads((check.BASE/"runs/qumond_g434_sources_1765639/summary.json").read_text())
for field in ("final_coarse_step","final_scale_factor","final_time","final_leaves","gas_mass","stars","sinks"):
    check.close(ref[field],past[field],rtol=1e-9)
check.close(ref["rms_force"],past["rms_force"][-1:])
clock,=check.records((check.ROOT/"rank_0.log").read_text(),"RAR_QUMOND_RESTART_CLOCK_V1",3)
check.close(clock,[195,ref["final_time"],ref["proper_time"]])
PY
sha256sum job.sbatch revision.txt check.py reference.json > artifacts.sha256
echo ARCHIVED_ENDPOINT_ONLY > COMPLETE
