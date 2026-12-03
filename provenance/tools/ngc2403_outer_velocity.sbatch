#!/bin/bash
#SBATCH --job-name=rar-outer-vfield
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_outer_velocity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_outer_velocity_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
revision=${1:?Pass the full RAR source commit}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ngc2403_outer_velocity.sbatch")
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/ngc2403_outer_velocity_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
mkdir "$root/revision"
geom=provenance/results/ngc2403_outer_velocity_20261203/geometry.json
git -C "$repo" archive "$revision" "$geom" provenance/tools/ngc2403_outer_velocity.py \
    provenance/tools/ngc2403_cpu512_radial_holdout.py provenance/tools/ngc2403_radial_contrast.py | tar -x -C "$root/revision"
cd "$root"
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
printf 'purpose=outer velocity measurements from four observed FITS maps\nRAMSES_snapshots=0\nbackups=0\n' > output_policy.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 --cpu-bind=cores env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    "$root/revision/provenance/tools/ngc2403_outer_velocity.py" "$project/data/things" "$root/revision/$geom" "$root"
sha256sum ring_fits.json contrasts.csv revision.txt job.sbatch output_policy.txt > artifacts.sha256
sha256sum -c --status artifacts.sha256
printf 'OUTER_VELOCITY_MEASUREMENTS_COMPLETE\n' > COMPLETE
