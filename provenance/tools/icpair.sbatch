#!/bin/bash
#SBATCH --job-name=rar-icpair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/icpair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/icpair_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/icpair.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/icpair_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
if type module >/dev/null 2>&1; then module purge; fi
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
input=$base/icgas_report_1760152
grep -Fxq ICGAS_REPORT_COMPLETE "$input/COMPLETE"
(cd "$input"; sha256sum -c --status artifacts.sha256 parents.sha256)
sha256sum "$input/artifacts.sha256" > parents.sha256
export MPLCONFIGDIR=$PWD/mplcache
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/icpair.py "$input"
sha256sum revision.txt job.sbatch parents.sha256 points.csv joint.csv bends.pdf bends.png > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo ICPAIR_COMPLETE > COMPLETE
