#!/bin/bash
#SBATCH --job-name=rar-dense-oct-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_oct_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_oct_check_%j.err
set -Eeuo pipefail
module purge
module load intel/tbb/2022.3
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=6ecf1decd4d5bf5e6c59f1b9cffa55cb13116762
src=$base/runs/zoom_dense_oct_1805107
out=$base/analysis/zoom_oct_check_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
(cd "$src"; sha256sum --strict --status -c inputs.sha256; grep -Fxq 95 FAILED; grep -Fxq 0 run/step_exit.txt; grep -q 'Run completed' run/rank_0.log)
ln -s "$src/run" "$src/one_step.json" .
git -C "$repo" show "$rev:provenance/tools/zoom_dense_oct.py" >zoom_dense_oct.py
cmp zoom_dense_oct.py <(sed 's/dict(step=step+1,/dict(step=int(step)+1,/' "$src/zoom_dense_oct.py")
shopt -s nullglob
outputs=(run/output_* run/backup_*)
test "${#outputs[@]}" = 0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB zoom_dense_oct.py >result.json
sha256sum "$src/inputs.sha256" job.sbatch zoom_dense_oct.py one_step.json result.json run/{step_exit.txt,oct.tsv,rank_*.log,gravity_kicks_*.tsv} >artifacts.sha256
echo DENSE_OCT_TRIAL_VERIFIED >COMPLETE
