#!/bin/bash
#SBATCH --job-name=rar-ddo52-ml
#SBATCH --partition=normal
#SBATCH --array=0-1
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_ml_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo52_ml_%A_%a.err
set -Eeuo pipefail
ulimit -c 0
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo52_mass_shape.sbatch")
keys=(natural robust)
map=${keys[${SLURM_ARRAY_TASK_ID:?}]}
free=$(df -B1 --output=avail "$base" |tail -1)
test "$free" -gt 536870912
mode=ml
extra=()
if [[ $# == 2 && "$2" == "--dale" ]]; then
    mode=table2
    extra=(--dale)
elif [[ $# != 1 ]]; then
    exit 2
fi
root=$base/analysis/ddo52_${mode}_${SLURM_ARRAY_JOB_ID:?}_${SLURM_ARRAY_TASK_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf '%s\n' "map=$map mode=$mode free_bytes=$free" 'DDO 52 fixed periodic 3D Poisson solves. No RAMSES evolution, backup or snapshot. Budget 256 MiB.' > output_policy.txt
git -C "$repo" archive "$rev" -- 'provenance/tools/*.py' \
 provenance/results/ddo52_disc_map_20261203/{sources.json,natural_disc_map_code.dat.gz,robust_disc_map_code.dat.gz} \
 provenance/results/ddo52_stellar_source_20261203/{summary.json,stellar_annuli.csv} \
 provenance/results/ddo52_force_grid_1630196/{resolution_rings.csv,results.sha256} \
 provenance/results/ddo52_fixed_field_1657967/{predicted_rings.csv,results.sha256} \
 provenance/results/rar_marginal_1759449/{ddo52.csv,report.json,artifacts.sha256} \
 provenance/results/ddo52_score_1662465/{score.json,results.sha256} \
 provenance/results/ddo52_hi_refit_1746289/{products/comparison.csv,artifacts.sha256} |tar xf -
find provenance -type f -print0 |sort -z |xargs -0 sha256sum > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
srun --ntasks=1 --cpu-bind=cores /home/kjhan/miniconda3/bin/python -Bs provenance/tools/ddo52_mass_shape.py "$map" "${extra[@]}" > analysis.log
test -z "$(find . \( -name '*.h5' -o -name 'output_[0-9]*' -o -name 'backup_[0-9]*' \) -print -quit)"
sha256sum --status -c inputs.sha256
sha256sum job.sbatch revision.txt output_policy.txt inputs.sha256 analysis.log {rings,shape}_{256,512}.csv > artifacts.sha256
sha256sum --status -c artifacts.sha256
echo DDO52_ML_FIELDS_COMPLETE > COMPLETE
