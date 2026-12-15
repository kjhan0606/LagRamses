#!/bin/bash
#SBATCH --job-name=rar-pair-zero
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_zero_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_zero_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
old=$base/runs/paired_step_1757472
pair=$base/runs/paired_z49_dt_from_1757472
src=$pair/newtonian/run
rev=${1:?commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_periodic_rhs.sbatch")
test -f "$pair/REVIEW_REQUIRED"
(cd "$old";sha256sum -c --status inputs.sha256)
(cd "$pair";sha256sum -c --status inputs.sha256 stage.sha256)
test "$(df -B1 --output=avail "$base" |tail -1)" -gt 67108864
root=$base/analysis/paired_zero_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/paired_periodic_rhs.f90" > probe.f90
ln -s "$src"/{composite_epoch_00000_leaf.tsv,gravity_kicks_00000.tsv} .
echo 'dbd233d358974a071369a2729c5f63c1338b94161f7b0cfc449e3fdf3fca03ab  gravity_kicks_00000.tsv' |sha256sum -c --status
for level in 4 5;do
    f=paired_force_$level.tsv
    cmp "$old/lcdm/run/$f" "$pair/lcdm/run/$f"
    cmp "$pair/half/run/$f" "$pair/lcdm/run/$f"
done
sha256sum "$pair"/{lcdm,half,newtonian}/run/run.log "$pair"/{half,lcdm}/run/paired_force*.tsv "$src"/{composite_epoch_00000_leaf.tsv,gravity_kicks_00000.tsv} > parent.sha256
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mpiifx -qopenmp -O3 probe.f90 -o probe
echo 'epoch norm mean relative_before relative_after max_error_vs_quad_over_norm max_shift' > offsets.txt
srun --mpi=pmi2 ./probe >> offsets.txt
git -C "$repo" show "$rev:provenance/tools/paired_step_inventory.py" > paired_step_inventory.py
env -u LD_LIBRARY_PATH PYTHONPATH="$root:$old/source/provenance/tools" /home/kjhan/miniconda3/bin/python -B - "$pair" <<'PY' > records.json
import json,sys
from pathlib import Path
from paired_first_step import log_check,verify
from paired_initial_force import native
from paired_base_source import audit
root=Path(sys.argv[1])
out={}
for key in ("lcdm","half"):
    path=root/key
    log=(path/"run/run.log").read_text()
    assert "*** DIAG" not in log
    log_check(log,"lcdm")
    out[key]=verify(log,path,"lcdm")
a=out["lcdm"]["records"][0]["a"]
import numpy as np
unit=float(np.float32(25/.6736))*float(np.float32(67.36))**2*1.e8/(3.08e24*a**3)
for lev in (4,5):
    _,_,_,check,rho=native(root/"lcdm/run",lev,a,unit)
    out[str(lev)]=check
    if lev==4:
        check["source"]=audit(root/"lcdm",rho)
print(json.dumps(out,indent=2,allow_nan=False))
PY
sha256sum --quiet -c parent.sha256
sha256sum revision.txt job.sbatch probe.f90 paired_step_inventory.py parent.sha256 offsets.txt records.json > artifacts.sha256
echo ZERO_MODE_DIAGNOSTIC > COMPLETE
