#!/bin/bash
#SBATCH --job-name=rar-l-p3r-audit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_p3r_audit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_l_p3r_audit_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
prior=$2
[[ $prior =~ ^/gpfs/kjhan/RAR_QUMOND/runs/peak_l_p3r_[a-zA-Z0-9]+$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_l_p3r_audit.sbatch")
(cd "$prior"
 grep -Fxq NATIVE_MPI_RESTART_MEASURED_ONLY COMPLETE
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_l_p3r.sbatch")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
out=$base/analysis/peak_l_p3r_audit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo "$prior" >parent.txt
for name in peak_l_p3r_audit peak_l_p3_audit;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
for name in check_grafic_zoom_reader check_qumond_cosmo_step;do
    git -C "$repo" show "$rev:tests/$name.py" > "$name.py"
done
for mode in continuous resume;do cp "$prior/$mode/effective.nml" "$mode.nml";done
cp "$prior"/{comparison.json,build.sha256,continuous/ic_sink} .
for f in inputs.sha256 logs.sha256 job.sbatch revision.txt jobid.txt; do cp "$prior/$f" "parent_$f";done
sha256sum "$prior"/{artifacts.sha256,inputs.sha256,logs.sha256} > parent.sha256
/home/kjhan/miniconda3/bin/python -sB peak_l_p3r_audit.py "$prior" > summary.json
sha256sum --strict --status -c parent.sha256
sha256sum revision.txt job.sbatch *.py *.json *.nml ic_sink build.sha256 parent* > artifacts.sha256
echo LCDM_P3_MPI_RESTART_COMPARISON_ONLY > COMPLETE
