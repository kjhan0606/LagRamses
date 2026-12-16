#!/bin/bash
#SBATCH --job-name=rar-angst-grid
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/angst_grid_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/angst_grid_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?}
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/angst_grid.sbatch")
out=$base/analysis/angst_grid_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{vla_angst_metadata,angst_grid}.py | tar -xf -
shift
dirs=()
for kind in base wide fine; do
    [[ $1 =~ ^[0-9]+$ ]]
    d=$base/analysis/angst_field_$1
    grep -Fxq "ANGST_FIELD_COMPLETE" "$d/COMPLETE"
    grep -Fxq "$kind" "$d/mode.txt"
    grep -Fxq 48430461ecc126f8f383125ed8fb86170259d46a "$d/revision.txt"
    (cd "$d"; sha256sum -c --status artifacts.sha256)
    sha256sum "$d"/{artifacts.sha256,fields.csv,rays.npz} >> parents.sha256
    dirs+=("$d")
    shift
done
srun -n1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -Bs provenance/tools/angst_grid.py "${dirs[@]}"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 comparison.csv > artifacts.sha256
echo ANGST_GRID_COMPLETE > COMPLETE
