#!/bin/bash
#SBATCH --job-name=rar-ngc1313
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1313_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1313_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1313.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/ngc1313_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/{lvhis_1759922/screen.csv,lvhis_na_1759984/screen.csv,ngc1313_inputs} | tar -xf -
input=/home/kjhan/BackUP/rar/data/mhongoose/w1_screen/s4g.csv
echo "335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357  $input" > parents.sha256
maps=/home/kjhan/BackUP/rar/data/lvhis_na
sed "s|  |  $maps/|" provenance/results/ngc1313_inputs/maps.sha256 >> parents.sha256
sha256sum -c --status parents.sha256
if type module >/dev/null 2>&1; then module purge; fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
echo "${2:?aperture}" > aperture.txt
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ngc1313.py "$maps" 256 "$2" > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt aperture.txt job.sbatch parents.sha256 summary.txt screen.csv fields.npz > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo NGC1313_COMPLETE > COMPLETE
