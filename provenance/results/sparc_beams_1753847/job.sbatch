#!/bin/bash
#SBATCH --job-name=rar-sparc-beams
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/sparc_beams_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/sparc_beams_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/sparc_beams.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/sparc_beams_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/sparc_matched_1753798/products/inventory.csv provenance/results/sparc_beam_inputs | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
data=/home/kjhan/BackUP/rar/data/sparc
echo "5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243  $data/SPARC_Lelli2016c.mrt" > parents.sha256
sha256sum "$data/Rotmod_LTG_official.zip" provenance/results/sparc_matched_1753798/products/inventory.csv provenance/results/sparc_beam_inputs/README.md >> parents.sha256
sha256sum -c --status parents.sha256
env -u LD_LIBRARY_PATH "$py" -B provenance/tools/test_sparc_matched.py
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/sparc_beams.py "$data" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo SPARC_BEAMS_COMPLETE > COMPLETE
