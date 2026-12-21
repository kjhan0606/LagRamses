#!/bin/bash
#SBATCH --job-name=rar-stellar-donors
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_stellar_donors_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_stellar_donors_%j.err
set -Eeuo pipefail
umask 077
module purge
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/zoom_stellar_donors.sbatch")
out=$base/analysis/zoom_stellar_donors_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/zoom_stellar_donors.py" >measure.py
export OPENBLAS_NUM_THREADS=1
for model in q l; do
    if [[ $model == q ]]; then
        dir=$base/runs/peak_birth_release_1791360/early
        index=00001
        n=4
    else
        dir=$base/runs/peak_l_p3r_AddKbgNh/continuous
        index=00002
        n=8
    fi
    snap=$dir/output_$index/data_$index.h5
    sha256sum "$snap" "$dir"/rank_*.log >>inputs.sha256
    env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB measure.py "$snap" "$n" "$model.csv" >"$model.json"
done
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt measure.py inputs.sha256 *.json *.csv >artifacts.sha256
echo COMPLETE >COMPLETE
