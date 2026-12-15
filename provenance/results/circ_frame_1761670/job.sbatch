#!/bin/bash
#SBATCH --job-name=rar-circ_frame
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/circ_frame_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/circ_frame_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/circ_frame.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/circ_frame_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/{circ_frame,n13bounds,lvhis_na}.py provenance/results/{circ_odd_1761639/fields.npz,lvhis_ring_1761575/rings.npz} | tar -xf -
sha256sum provenance/results/{circ_odd_1761639/fields.npz,lvhis_ring_1761575/rings.npz} > parents.sha256
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/circ_frame.py
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 summary.csv trials.csv > artifacts.sha256
echo CIRC_FRAME_COMPLETE > COMPLETE
