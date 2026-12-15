#!/bin/bash
#SBATCH --job-name=ddo168-steady
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_steady_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_steady_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo168_steady.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo168_steady_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'DDO 168 H I velocity moments. No dumps or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo168_cubes/files.sha256 provenance/results/sparc_pair_inputs provenance/results/ddo168_moments/maps.sha256 provenance/results/ddo168_light_1755630/products/summary.csv | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
for parent in ddo168_bridge_1756645 ddo168_odd_1756615 ddo168_projected_1756468 ddo168_components_1756387 ddo168_jointlines_1756429 ddo168_dense_1756447_{0..2}; do
  (cd "$base/$parent"; test -s COMPLETE; sha256sum -c --status artifacts.sha256)
  sha256sum "$base/$parent"/products/* >> parents.sha256
done
srun --ntasks=1 --cpus-per-task=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo168_odd.py "$base" products --steady > summary.txt
cmp products/rings.csv "$base/ddo168_odd_1756615/products/rings.csv"
cmp products/scores.csv "$base/ddo168_odd_1756615/products/scores.csv"
cmp products/bridge.csv "$base/ddo168_bridge_1756645/products/bridge.csv"
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO168_STEADY_COMPLETE > COMPLETE
