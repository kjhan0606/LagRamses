#!/bin/bash
#SBATCH --job-name=rar-g480-moments
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g480_moments_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g480_moments_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g480_moments.sbatch")
out=$base/analysis/g480_moments_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/g480_{temp,moments}.py | tar -xf -
shift
dirs=()
for kind in CONTROL HALF QUARTER; do
    [[ $1 =~ ^[0-9]+$ ]]
    d=$base/runs/g480_region_run_$1
    grep -Fxq "G480_REGION_${kind}_COMPLETE" "$d/COMPLETE"
    cmp revision.txt "$d/revision.txt"
    (cd "$d"; sha256sum -c --status inputs.sha256 artifacts.sha256)
    sha256sum "$d"/{inputs.sha256,artifacts.sha256,zoom/region.csv} >> parents.sha256
    dirs+=("$d")
    shift
done
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -Bs provenance/tools/g480_moments.py "${dirs[@]}"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 comparison.csv > artifacts.sha256
echo G480_MOMENTS_COMPLETE > COMPLETE
