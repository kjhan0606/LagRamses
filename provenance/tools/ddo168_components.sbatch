#!/bin/bash
#SBATCH --job-name=ddo168-components
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_components_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_components_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo168_components.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo168_components_${SLURM_JOB_ID:?}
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
for parent in ddo168_moments_1756264; do
  (cd "$base/$parent"; test -s COMPLETE; sha256sum -c --status artifacts.sha256)
  sha256sum "$base/$parent"/products/*.csv >> parents.sha256
done
data=/home/kjhan/BackUP/rar/data/rar_pair_168_300
sed -n "/DDO168/s|  |  $data/|p" provenance/results/{sparc_pair_inputs,ddo168_moments}/maps.sha256 >> parents.sha256
sed "s|  |  $data/|" provenance/results/ddo168_cubes/files.sha256 >> parents.sha256
sha256sum provenance/results/ddo168_light_1755630/products/summary.csv >> parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 --cpus-per-task=4 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo168_components.py "$base" products "$data"
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO168_COMPONENTS_COMPLETE > COMPLETE
