#!/bin/bash
#SBATCH --job-name=rar-angst-match
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/angst_match_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/angst_match_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 1073741824
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/angst_match.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/angst_match_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
p=provenance/results
git -C "$repo" archive "$rev" provenance/tools/{vla_angst_metadata,angst_match}.py "$p"/angst_odd_1764021/{angles.csv,artifacts.sha256} "$p"/vla_angst_light_1763831/{beams.csv,artifacts.sha256} "$p"/angst_hi0_1763900/{calibration.csv,artifacts.sha256} | tar -xf -
for d in "$p"/*; do (cd "$d"; sha256sum -c --ignore-missing artifacts.sha256); done
sha256sum "$p"/*/*.csv provenance/tools/*.py > parents.sha256
shift
dirs=()
for mesh in base fine; do
    [[ $1 =~ ^[0-9]+$ ]]
    d=/gpfs/kjhan/RAR_QUMOND/analysis/angst_plane_$1
    grep -Fxq ANGST_PLANE_COMPLETE "$d/COMPLETE"
    grep -Fxq "$mesh" "$d/mode.txt"
    grep -Fxq 2756f31e23863c9780ed9495f77d57792f3581f1 "$d/revision.txt"
    (cd "$d"; sha256sum -c --status artifacts.sha256)
    sha256sum "$d"/{artifacts.sha256,planes.npz,rays.npz} >> parents.sha256
    dirs+=("$d")
    shift
done
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/angst_match.py "${dirs[@]}"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 details.csv ranges.csv > artifacts.sha256
echo ANGST_MATCH_COMPLETE > COMPLETE
