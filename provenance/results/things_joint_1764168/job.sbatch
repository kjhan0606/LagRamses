#!/bin/bash
#SBATCH --job-name=rar-things-joint
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/things_joint_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/things_joint_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 1073741824
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/things_joint.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/things_joint_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
p=provenance/results
git -C "$repo" archive "$rev" provenance/tools/{vla_angst_metadata,things_joint}.py | tar -xf -
sha256sum provenance/tools/*.py > parents.sha256
shift
dirs=()
for mesh in 4 2; do
    [[ $1 =~ ^[0-9]+$ ]]
    d=/gpfs/kjhan/RAR_QUMOND/analysis/things_grav_$1
    grep -Fxq THINGS_GRAV_COMPLETE "$d/COMPLETE"
    grep -Fxq "$mesh" "$d/dx.txt"
    grep -Fxq fbf868cb95805a477ae35652ecbc219061aee44f "$d/revision.txt"
    (cd "$d"; sha256sum -c --status artifacts.sha256)
    sha256sum "$d"/{artifacts.sha256,details.csv,sources.csv,summary.csv} >> parents.sha256
    dirs+=("$d")
    shift
done
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/things_joint.py "${dirs[@]}"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 ranges.csv summary.csv > artifacts.sha256
echo THINGS_JOINT_COMPLETE > COMPLETE
