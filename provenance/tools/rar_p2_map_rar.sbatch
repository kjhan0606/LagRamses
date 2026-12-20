#!/bin/bash
#SBATCH --job-name=rar-p2-map-rar
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_map_rar_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_map_rar_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_p2_map_rar.sbatch)
out=$base/rar_p2_map_rar_${SLURM_JOB_ID:?}
mkdir "$out";cd "$out"
trap 'echo "$LINENO" > FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 1073741824
echo "Only integrated emission, channel counts, optical profiles and model accelerations. No measured rotation data, snapshots or backups. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/rar_p2_map_rar.py >plot.py
src=results/rar_p2_map_transfer_1795190
for f in summary.csv scores.csv fields.csv limits.csv; do
    show "$src/$f" >"$f"
    show "$src/artifacts.sha256" |grep -F "  $f" >>inputs.sha256
done
sha256sum --strict --status -c inputs.sha256
export MPLCONFIGDIR=$out/mpl
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB plot.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt plot.py inputs.sha256 predictions.csv stats.csv shifts.csv report.json rar.pdf rar.png >artifacts.sha256
echo MAP_PREDICTION_RAR_VERIFIED >COMPLETE
