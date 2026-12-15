#!/bin/bash
#SBATCH --job-name=rar-circ_odd
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/circ_odd_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/circ_odd_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/circ_odd.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/circ_odd_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/{circ_odd,lvhis_na}.py provenance/results/{lvhis_1759922/screen.csv,lvhis_w1_1761130/symmetry.csv,lvhis_outer_1760979/screen.csv,lvhis_origins_1761157/common.csv,lvhis_outer_inputs,lvhis_w1_inputs,lvhis_wide_inputs,lvhis_light_1761248/summary.csv,lvhis_ring_1761575/rings.npz,circ_sky_1761614/light.csv} | tar -xf -
maps=/home/kjhan/BackUP/rar/data
sed "s|  |  $maps/lvhis_beams/|" provenance/results/lvhis_outer_inputs/maps.sha256 > parents.sha256
sed "s|  |  $maps/lvhis_w1/|" provenance/results/lvhis_w1_inputs/maps.sha256 >> parents.sha256
sed "s|  |  $maps/lvhis_wide/|" provenance/results/lvhis_wide_inputs/maps.sha256 >> parents.sha256
sha256sum provenance/results/{lvhis_light_1761248/summary.csv,lvhis_ring_1761575/rings.npz,circ_sky_1761614/light.csv} >> parents.sha256
sha256sum -c --status parents.sha256
if type module >/dev/null 2>&1; then module purge; fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/circ_odd.py "$maps" > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.csv light.csv trials.csv fields.npz > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo CIRC_ODD_COMPLETE > COMPLETE
