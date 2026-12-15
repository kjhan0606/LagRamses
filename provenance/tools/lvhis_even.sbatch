#!/bin/bash
#SBATCH --job-name=rar-lvhis_even
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lvhis_even_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lvhis_even_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/lvhis_even.sbatch")
test "$(df -B1 --output=avail "$base" | tail -1)" -gt 1073741824
root=$base/lvhis_even_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
if type module >/dev/null 2>&1; then module purge; fi
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
shift
test "$#" = 4
dirs=("$base/ngc1313_1760006" "$base/ngc1313_1760007")
for id in "$@"; do
    [[ $id =~ ^[0-9]+$ ]]
    dirs+=("$base/ic5152_$id")
done
for dir in "${dirs[@]}"; do
    (cd "$dir"; sha256sum -c --status artifacts.sha256 parents.sha256)
    sha256sum "$dir/artifacts.sha256" >> parents.sha256
done
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/lvhis_even.py "${dirs[@]}" > summary.txt
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/ic5152_audit.py "${dirs[@]:2}" > audit.txt
sha256sum revision.txt job.sbatch parents.sha256 summary.txt profiles.csv pairs.csv sensitivity.csv audit.txt > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo LVHIS_EVEN_COMPLETE > COMPLETE
