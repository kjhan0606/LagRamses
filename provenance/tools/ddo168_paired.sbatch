#!/bin/bash
#SBATCH --job-name=ddo168-paired
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_paired_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_paired_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo168_paired.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo168_paired_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'DDO 168 Paired error tables. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/ddo168_paired.py | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
for parent in ddo168_orient_1756772 ddo168_finepa_1756806_{0..2}; do
  (cd "$base/$parent"; test -s COMPLETE; sha256sum -c --status artifacts.sha256)
  sha256sum "$base/$parent"/products/* >> parents.sha256
done
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo168_paired.py "$base" products > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO168_PAIRED_COMPLETE > COMPLETE
