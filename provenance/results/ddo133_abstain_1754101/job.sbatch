#!/bin/bash
#SBATCH --job-name=rar-d13-abstain
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_abstain_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_abstain_%j.err
set -Eeuo pipefail
umask 077
project=/home/kjhan/BackUP/rar
repo=$project/build/rar_qumond_amr_history_20261107
maps=$project/data/littlethings/ddo133
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo133_abstain_${SLURM_JOB_ID:?}
revision=${1:?Pass full revision}
test "$(git -C "$repo" rev-parse "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/ddo133_abstain.sbatch")
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 16777216
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$revision" > revision.txt
src=/gpfs/kjhan/RAR_QUMOND/analysis/ddo133_pressline_1754091
(cd "$src";grep -Fxq COMPLETE COMPLETE;grep -Fxq c243296365284fc83b0888fcc22bec8e2add154a revision.txt;sha256sum -c --status inputs.sha256;sha256sum -c --status results.sha256)
git -C "$repo" show "$revision:provenance/tools/ddo133_abstain.py" > run.py
cp "$src/trials.npz" .
old=/gpfs/kjhan/RAR_QUMOND/analysis/ddo133_beamline_1754065
(cd "$old";grep -Fxq COMPLETE COMPLETE;sha256sum -c --status results.sha256)
cp "$old/trials.npz" previous.npz
echo "6f08dc8eba4e3e538330b409ac78803bf5c68540607786b55924331f5940133d  previous.npz" | sha256sum -c -
echo "4d10890938a3b3b883064bc0c97d2a75055d52fc01f76ee7909aa7e2ee4c4f41  trials.npz" | sha256sum -c -
sha256sum job.sbatch revision.txt run.py previous.npz trials.npz > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B run.py > analysis.log
sha256sum -c --status inputs.sha256
sha256sum inputs.sha256 limits.csv scores.csv summary.csv analysis.log > results.sha256
echo COMPLETE > COMPLETE
