#!/bin/bash
#SBATCH --job-name=rar-ngc5963-hi
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc5963_apertif_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc5963_apertif_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
rev=${1:?Pass the full revision}
input=${2:?Pass the verified public data directory}
base=/gpfs/kjhan/RAR_QUMOND/analysis
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc5963_apertif_slab.sbatch")
test -f "$input/COMPLETE"
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/ngc5963_apertif_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$input/inputs.sha256" inputs.sha256
(cd "$input" && sha256sum --strict -c "$root/inputs.sha256")
git -C "$repo" show "$rev:provenance/tools/ngc5963_apertif_slab.py" > measure.py
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B measure.py "$input"
sha256sum revision.txt measure.py inputs.sha256 summary.json dirty_moment0_{55,75}.fits > artifacts.sha256
echo NGC5963_DIRTY_INTEGRAL_COMPLETE > COMPLETE
