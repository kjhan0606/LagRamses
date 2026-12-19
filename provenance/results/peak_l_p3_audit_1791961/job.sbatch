#!/bin/bash
#SBATCH --job-name=rar-l-p3-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_p3_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_p3_audit_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
prior=/gpfs/kjhan/RAR_QUMOND/runs/peak_l_p3_2ufciB1E
pin=13744e03b875e63e508c97e024c620864fb8ac52
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_l_p3_audit.sbatch")
(cd "$prior"
 grep -Fxq "$pin" revision.txt
 grep -Fxq 1791957 jobid.txt
 grep -Fxq LCDM_P3_MPI_LOGS_ONLY COMPLETE
 cmp job.sbatch <(git -C "$repo" show "$pin:provenance/tools/peak_l_p3.sbatch")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
out=$base/analysis/peak_l_p3_audit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$prior" > parent.txt
git -C "$repo" show "$rev:provenance/tools/peak_l_p3_audit.py" >audit.py
for name in check_grafic_zoom_reader check_qumond_cosmo_step;do
    git -C "$repo" show "$rev:tests/$name.py" > "$name.py"
done
for mode in off on;do
    cp "$prior/$mode/effective.nml" "$mode.nml"
    cp "$prior/$mode/tree.json" "$mode.tree.json"
done
cp "$prior/off/ic_sink" .
cp "$prior/logs.sha256" parent_logs.sha256
cp "$prior/inputs.sha256" parent_inputs.sha256
sha256sum "$prior"/{artifacts.sha256,inputs.sha256,logs.sha256} > parent.sha256
/home/kjhan/miniconda3/bin/python -sB audit.py "$prior" > summary.json
sha256sum --strict --status -c parent.sha256
sha256sum revision.txt job.sbatch *.py *.json *.nml ic_sink parent.txt parent*.sha256 > artifacts.sha256
echo LCDM_P3_MPI_AGN_PAIR_VERIFIED > COMPLETE
