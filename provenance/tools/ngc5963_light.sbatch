#!/bin/bash
#SBATCH --job-name=rar-ngc5963-light
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc5963_light_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc5963_light_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
data=$project/data/awes/ngc5963_stellar
rev=${1:?Pass the full revision}
base=/gpfs/kjhan/RAR_QUMOND/analysis
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc5963_light.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/ngc5963_light_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
manifest=provenance/results/ngc5963_stellar_inputs/irsa.sha256
git -C "$repo" archive "$rev" provenance/tools "$manifest" | tar -xf -
(cd "$data" && sha256sum --strict -c "$root/$manifest")
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B \
    provenance/tools/ngc5963_light.py "$data"
(cd "$data" && sha256sum --strict --status -c "$root/$manifest")
sha256sum revision.txt "$manifest" geometry.json apertures.csv annuli.csv > artifacts.sha256
echo NGC5963_S4G_AUDIT_COMPLETE > COMPLETE
