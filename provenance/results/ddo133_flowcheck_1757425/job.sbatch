#!/bin/bash
#SBATCH --job-name=ddo133-flowcheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_flowcheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_flowcheck_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_flowcheck.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_flowcheck_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'DDO 133 mock harmonics only. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/ddo133_flowcheck.py | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
lo=$base/ddo133_beamflow_1757418
hi=$base/ddo133_beamflow_1757419
for path in "$lo" "$hi"; do
    (cd "$path"; grep -Fxq DDO133_BEAMFLOW_COMPLETE COMPLETE; grep -Fxq 556f702251ef9dcf2ca02d58de501a32c5eb73d9 revision.txt; sha256sum -c --status artifacts.sha256)
done
grep -Fxq 72 "$lo/steps.txt"
grep -Fxq 144 "$hi/steps.txt"
cmp "$lo/parents.sha256" "$hi/parents.sha256"
sha256sum "$lo"/products/* "$hi"/products/* > parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_flowcheck.py "$lo/products" "$hi/products" products > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_FLOWCHECK_COMPLETE > COMPLETE
