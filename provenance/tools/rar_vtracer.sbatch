#!/bin/bash
#SBATCH --job-name=rar-vtracer
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_vtracer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_vtracer_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
parent=909448c7745e75f8fe1cb65ced81030efc00eeb5
arch=provenance/results/rar_vwindow_1762117
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_vtracer.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 134217728
out=$base/analysis/rar_vtracer_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" "$parent" > revisions.txt
git -C "$repo" show "$rev:provenance/tools/rar_vtracer.py" > rar_vtracer.py
for file in rar_isoquad.py rar_vwindow.py rar_vscale.py selected.csv; do
    git -C "$repo" show "$parent:$arch/vwindow/$file" > "$file"
done
git -C "$repo" show "$parent:$arch/vwindow/bounds.csv" > reference_bounds.csv
mkdir provenance
git -C "$repo" archive "$parent" -- \
    "$arch/surface/provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512" \
    "$arch/surface/provenance/results/rar_direction_1760527/rays/snapshots.json" | tar -xf - -C provenance --strip-components=5
find provenance -type f -print0 | sort -z | xargs -0 sha256sum > inputs.sha256
sha256sum *.py *.csv job.sbatch revisions.txt >> inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
/home/kjhan/miniconda3/bin/python -EsB rar_vtracer.py > report.txt
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 bounds.csv power.csv summary.json report.txt > artifacts.sha256
echo RAR_VERTICAL_TRACER_WEIGHTING_CHECKED > COMPLETE
