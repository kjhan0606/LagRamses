#!/bin/bash
#SBATCH --job-name=rar-halogas
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/halogas_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/halogas_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/halogas.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/halogas_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/halogas.py provenance/tools/lvhis_na.py provenance/results/{lvhis_inputs,halogas_inputs,mhongoose_centres/geometry.csv,rar_feature_sample_20261203/centres.csv} | tar -xf -
input=/home/kjhan/BackUP/rar/data/mhongoose/w1_screen/s4g.csv
echo "335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357  $input" > parents.sha256
sha256sum -c --status parents.sha256
if type module >/dev/null 2>&1; then module purge; fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/halogas.py "$input" /home/kjhan/BackUP/rar/data/halogas/dr1v2 > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.txt screen.csv maps.sha256 > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo HALOGAS_COMPLETE > COMPLETE
