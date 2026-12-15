#!/bin/bash
#SBATCH --job-name=rar-dual-replay
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dual_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dual_replay_%j.err
set -Eeuo pipefail
ulimit -c 0
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_dual_replay.sbatch")
parent=${2:?analysis ID}
test "${parent//[0-9]/}" = ''
prior=$base/analysis/dual64_audit_$parent
root=$base/analysis/dual_replay_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$parent" > parent.txt
(cd "$prior";grep -Fxq DUAL64_COMPARISON COMPLETE;sha256sum -c --status artifacts.sha256 parents.sha256 inputs.sha256)
cp -r "$prior"/{audit.json,growth.csv,vectors.csv,compact} .
git -C "$repo" show "$rev:provenance/tools/paired_dual_replay.py" > paired_dual_replay.py
sha256sum revision.txt parent.txt job.sbatch paired_dual_replay.py compact/*.npz *.csv audit.json > inputs.sha256
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
/home/kjhan/miniconda3/bin/python -B paired_dual_replay.py > replay.log
sha256sum --status -c inputs.sha256
sha256sum inputs.sha256 replay.log > artifacts.sha256
echo DUAL_REPLAY_PASSED > COMPLETE
