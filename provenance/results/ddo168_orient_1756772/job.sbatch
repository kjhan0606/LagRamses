#!/bin/bash
#SBATCH --job-name=ddo168-orient
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_orient_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_orient_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo168_orient.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo168_orient_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'DDO 168 Static QUMOND and flow analysis. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo168_cubes/files.sha256 provenance/results/sparc_pair_inputs provenance/results/ddo168_moments/maps.sha256 provenance/results/ddo168_light_1755630/products/summary.csv | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
data=/home/kjhan/BackUP/rar/data/rar_pair_168_300
sed -n -E "/UGC08320|DDO168/s|  |  $data/|p" provenance/results/sparc_pair_inputs/maps.sha256 > parents.sha256
test "$(wc -l <parents.sha256)" = 3
sha256sum -c --status parents.sha256
for parent in ddo168_components_1756387 ddo168_steady_1756718; do
  (cd "$base/$parent"; test -s COMPLETE; sha256sum -c --status artifacts.sha256)
  sha256sum "$base/$parent"/products/* >> parents.sha256
done
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo168_orient.py "$data" "$base" products > summary.txt
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO168_ORIENT_COMPLETE > COMPLETE
