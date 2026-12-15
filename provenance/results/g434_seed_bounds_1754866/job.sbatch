#!/bin/bash
#SBATCH --job-name=rar-g434-seedlim
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_seed_bounds_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_seed_bounds_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/g434_seed_bounds_${SLURM_JOB_ID:?}
test "$(git -C "$repo" rev-parse --verify "$1^{commit}")" = "$1"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/g434_seed_bounds.sbatch")
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 1073741824
mkdir "$root"
cd "$root"
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" archive "$1" provenance/tools/lcdm_g434_{sampling,holdback}.py provenance/tools/g434_seed_bounds.py \
    patch/lagRamses/sink_particle.kjhan.f90 amr/units.f90 \
    provenance/results/{lcdm_g434_twelve_1753530/effective.nml,lcdm_g434_stellar_start_1752536/zoom/effective.nml,g434_cool13_1752272/adaptive/header.json,ddo154_force_grid_1749741/profile.json} |tar -x
cmp provenance/results/lcdm_g434_twelve_1753530/effective.nml "$base/runs/lcdm_g434_twelve_from_1752802/zoom/effective.nml"
sha256sum job.sbatch revision.txt patch/lagRamses/*.f90 amr/units.f90 provenance/tools/*.py provenance/results/*/*/* provenance/results/*/*.nml provenance/results/ddo154_force_grid_1749741/profile.json > inputs.sha256
/home/kjhan/miniconda3/bin/python -EB provenance/tools/g434_seed_bounds.py
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 bounds.csv job.sbatch revision.txt > results.sha256
echo G434_SEED_BOUNDS_COMPLETE > COMPLETE
