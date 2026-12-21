#!/bin/bash
#SBATCH --job-name=d47-trgb-distance
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:08:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_trgb_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_trgb_%j.err
set -Eeuo pipefail
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
mkdir "$base/ddo47_trgb_distance_$SLURM_JOB_ID"
cd "$base/ddo47_trgb_distance_$SLURM_JOB_ID"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo47_trgb_distance.sbatch")
cp "$0" job.sbatch
echo "$rev" > revision.txt
src=$(mktemp -d)
trap 'rm -rf -- "$src"' EXIT
git -C "$repo" archive "$rev" provenance/tools | tar -x -C "$src"
export MPLCONFIGDIR="$src/mpl" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for path in "$base"/ddo47_outer_1756508_{0..5} "$base"/ddo47_separate_1756563 "$base"/ddo47_wide_1756630; do
    (cd "$path"; test -s COMPLETE; sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$path"/products/*.csv >>inputs.sha256
done
py=/home/kjhan/miniconda3/bin/python
cp "$src/provenance/tools/ddo47_smooth.py" .
for d in 5.2 7.2 8.04 8.8; do
    env -u LD_LIBRARY_PATH "$py" -B "$src/provenance/tools/ddo47_smooth.py" "$base" "$d" wide --distance-mpc "$d"
done
for table in rings summary; do cmp "5.2/$table.csv" "$base/ddo47_wide_1756630/products/$table.csv"; done
sha256sum --strict --status -c inputs.sha256
sha256sum */*.csv job.sbatch revision.txt inputs.sha256 ddo47_smooth.py >artifacts.sha256
echo DDO47_TRGB_DISTANCE_VERIFIED >COMPLETE
