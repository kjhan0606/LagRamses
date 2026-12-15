#!/bin/bash
#SBATCH --job-name=rar-mhg-middle
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_middle_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/mhongoose_middle_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/mhongoose_middle.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/mhongoose_middle_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/mhongoose_centres provenance/results/mhongoose_middle_inputs provenance/results/rar_feature_sample_20261203/centres.csv | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
input=/home/kjhan/BackUP/rar/data/mhongoose/deep
manifest=$PWD/provenance/results/mhongoose_middle_inputs/inputs.sha256
awk -F, 'NR>1 {print $4"  "$1}' provenance/results/mhongoose_middle_inputs/files.csv > "$manifest"
sed "s|  |  $input/|" "$manifest" > parents.sha256
sha256sum -c --status parents.sha256
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/mhongoose_middle.py "$input" products > summary.txt
(cd "$input"; sha256sum -c --status "$manifest")
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 summary.txt products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo MHONGOOSE_MIDDLE_COMPLETE > COMPLETE
