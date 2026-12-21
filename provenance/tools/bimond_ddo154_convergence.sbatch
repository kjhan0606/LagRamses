#!/bin/bash
#SBATCH --job-name=rar-ddo154-ratio
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_ratio_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_ratio_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?source revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/bimond_ddo154_convergence.sbatch")
out="$base/bimond_ddo154_convergence_${SLURM_JOB_ID:?}"
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
module purge
module load gnu13/13.2.0
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
printf '%s\n' "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:provenance/tools/bimond_ddo154_convergence.py" > compare.py
runs=("$base"/bimond_ddo154_disc_1768618_{0,1,2})
if [[ -n ${2:-} ]]; then
    [[ $2 =~ ^[0-9]+$ ]]
    runs+=("$base"/bimond_ddo154_disc_"$2"_{3,4})
fi
for dir in "${runs[@]}"; do
    test -s "$dir/COMPLETE"
    (cd "$dir" && sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$dir"/{curves.csv,summary.json,inputs.sha256} >> sources.sha256
done
/home/kjhan/miniconda3/bin/python -sB compare.py "${runs[@]}"
sha256sum --strict --status -c sources.sha256
sha256sum comparison.json revision.txt job.sbatch compare.py sources.sha256 > artifacts.sha256
echo DDO154_RING_COMPARISON_COMPLETE > COMPLETE
