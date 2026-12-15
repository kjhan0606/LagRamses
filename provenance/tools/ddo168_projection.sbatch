#!/bin/bash
#SBATCH --job-name=rar-d168-project
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_projection_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo168_projection_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo168_projection.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo168_projection_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. SPARC radii and errors only. No measured speed values, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/sparc_pair_inputs | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
export MPLCONFIGDIR="$root/mpl"
for parent in ddo168_field_1755705 ddo168_refine_1755712 ddo168_mass_1755727; do
  (cd "$base/$parent"; test -s COMPLETE; sha256sum -c --status artifacts.sha256; sha256sum -c --status parents.sha256)
  sha256sum "$base/$parent"/products/*.csv >> parents.sha256
done
data=/home/kjhan/BackUP/rar/data/sparc
echo "9108994b12cc401b94a1768beca61c53ec354779385c9c9cc571049f3043244c  $data/MassModels_Lelli2016c.mrt" >> parents.sha256
echo "5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243  $data/SPARC_Lelli2016c.mrt" >> parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo168_projection.py "$base" "$data" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO168_PROJECTION_COMPLETE > COMPLETE
