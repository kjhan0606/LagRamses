#!/bin/bash
#SBATCH --job-name=rar-2403-mass
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_mass_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2403_mass_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?Pass full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc2403_mass_link.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 16777216
out=$base/analysis/ngc2403_mass_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" \
    provenance/tools/{ngc2403_mass_link,ngc2403_cpu512_radial_holdout,ngc2403_external_halo}.py \
    provenance/results/ngc2403_external_halo_1324385/rings.csv \
    provenance/results/ngc2403_bend_data_1749496/bends.json \
    provenance/results/ngc2403_fr02_boxes_20261118/population/masses.csv | tar -x
sha256sum job.sbatch revision.txt provenance/tools/*.py provenance/results/*/*.* provenance/results/*/population/masses.csv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ngc2403_mass_link.py > comparison.json
sha256sum -c --status inputs.sha256
sha256sum comparison.json inputs.sha256 > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo NGC2403_MASS_LINK_COMPLETE > COMPLETE
