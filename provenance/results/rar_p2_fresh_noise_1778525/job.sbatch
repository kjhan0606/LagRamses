#!/bin/bash
#SBATCH --job-name=rar-p2-fresh-noise
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fresh_noise_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fresh_noise_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
src=$base/rar_p2_fit_dense_1778466
out=$base/rar_p2_fresh_noise_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/rar_paper2_fresh_noise.sbatch")
(cd "$src"; grep -Fxq DR1_FIT_DENSE_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
printf '%s\n' "$1" > revision.txt
git -C "$repo" archive "$1" provenance/tools/{rar_paper2_fresh_noise,rar_paper2_wallaby_fit_dense,rar_paper2_wallaby_shape,rar_paper2_wallaby_mock_velocity,rar_paper2_wallaby_hi_radial,rar_paper2_wallaby_optical_geometry}.py | tar xf -
git -C "$repo" show "$1:provenance/results/rar_p2_axis_audit_1778429/corrected.json" > frozen.json
ln -s "$src/library.npz" .
sha256sum job.sbatch revision.txt frozen.json library.npz provenance/tools/*.py > inputs.sha256
export OPENBLAS_NUM_THREADS=$SLURM_CPUS_PER_TASK OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/rar_paper2_fresh_noise.py > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt frozen.json scores.csv recovery.csv group_logs.npz replicate.json summary.txt > artifacts.sha256
echo DR1_FRESH_NOISE_VERIFIED > COMPLETE
