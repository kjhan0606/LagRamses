#!/bin/bash
#SBATCH --job-name=rar-ml-precision
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/sparc_mass_precision_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/sparc_mass_precision_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/sparc_mass_precision.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/sparc_mass_precision_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
data=/home/kjhan/BackUP/rar/data/sparc
echo "5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243  $data/SPARC_Lelli2016c.mrt" > parents.sha256
sha256sum "$data/Rotmod_LTG_official.zip" >> parents.sha256
echo "9095be1e6d594f974e9c8b67aca7c1e67c48c44e015ac3b70b15843e915b6cd1  /home/kjhan/BackUP/rar/reports/sparc_rar_galaxy_influence_1266796/leave_one_out.csv" >> parents.sha256
parent=$base/sparc_cross_pairs_1755516
sha256sum -c --status parents.sha256
grep -Fxq SPARC_CROSS_PAIRS_COMPLETE "$parent/COMPLETE"
grep -Fxq 67c143a1d30b1b520458be01acb6643e59dea50c "$parent/revision.txt"
(cd "$parent"; sha256sum -c --status artifacts.sha256)
sha256sum "$parent/artifacts.sha256" >> parents.sha256
cp "$parent/products/summary.csv" prior.csv
sha256sum prior.csv >> parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/sparc_mass_precision.py "$data" products
parent=$base/sparc_cross_pairs_1755516
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo SPARC_MASS_PRECISION_COMPLETE > COMPLETE
