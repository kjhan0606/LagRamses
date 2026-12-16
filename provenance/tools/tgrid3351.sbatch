#!/bin/bash
#SBATCH --job-name=rar-tgrid3351
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/tgrid3351_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/tgrid3351_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=${1:?}
test "$(df -B1 --output=avail /gpfs/kjhan/RAR_QUMOND | tail -1)" -gt 1073741824
test "$(git -C "$repo" rev-parse "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/tgrid3351.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/tgrid3351_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
p=provenance/results
git -C "$repo" archive "$rev" provenance/tools/{vla_angst_metadata,tgrid3351,ngc2403_external_halo,ngc2403_cpu512_radial_holdout}.py "$p/things_meta_1764128/geometry.csv" | tar -xf -
sha256sum provenance/tools/*.py "$p/things_meta_1764128/geometry.csv" > parents.sha256
shift
dirs=()
for id in 1764225 1764226 1764227; do
    test "$1" = "$id"
    d=/gpfs/kjhan/RAR_QUMOND/analysis/tfield3351_$1
    grep -Fxq TFIELD3351_COMPLETE "$d/COMPLETE"
    grep -Fxq "$(sha256sum "$p/things_meta_1764128/geometry.csv")" "$d/parents.sha256"
    grep -Fxq cb01b270c36876aa0ee5f7653811d51ac11539fc "$d/revision.txt"
    (cd "$d"; sha256sum -c --status artifacts.sha256)
    sha256sum "$d"/{artifacts.sha256,bends.csv,sources.csv,rings.csv,forces.npz} >> parents.sha256
    dirs+=("$d")
    shift
done
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR="$out/mpl"
srun -n1 /home/kjhan/miniconda3/bin/python -EsB provenance/tools/tgrid3351.py "${dirs[@]}"
sha256sum -c --status parents.sha256
sha256sum revision.txt job.sbatch parents.sha256 pairs.csv changes.csv offsets.csv > artifacts.sha256
echo TGRID3351_COMPLETE > COMPLETE
