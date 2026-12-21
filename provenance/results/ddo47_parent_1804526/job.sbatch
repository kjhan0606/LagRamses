#!/bin/bash
#SBATCH --job-name=ddo47-parent
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_parent_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_parent_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo47_parent.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo47_parent_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Photometric candidate screen. No measured speed values, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
for parent in dwarf_so_1755149 ddo47_outer_1756508_0; do
  (cd "$base/$parent"; test -s COMPLETE; sha256sum -c --status artifacts.sha256)
  sha256sum "$base/$parent"/artifacts.sha256 >> parents.sha256
done
sha256sum "$base"/dwarf_so_1755149/products/{summary.json,candidate_m200c.csv} "$base"/ddo47_outer_1756508_0/products/summary.csv >> parents.sha256
for distance in "${@:2}"; do
  case "$distance" in 5.2|7.2|8.04|8.8) ;; *) exit 2 ;; esac
  srun --ntasks=1 env -u PYTHONPATH -u PYTHONHOME -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo47_parent.py "$base" "d$distance" --distance-mpc "$distance"
done
srun --ntasks=1 env -u PYTHONPATH -u PYTHONHOME -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo47_parent.py "$base" products
for name in summary scenarios shortlist; do
    cmp "products/$name.csv" <(git -C "$repo" show "$rev:provenance/results/ddo47_parent_1756650/products/$name.csv")
done
sha256sum -c --status parents.sha256
shopt -s nullglob
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* d*/*.csv > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO47_PARENT_COMPLETE > COMPLETE
