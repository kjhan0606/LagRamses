#!/bin/bash
#SBATCH --job-name=rar-d13-choices
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_choices_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_choices_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_choices.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_choices_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Static disc analysis. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools provenance/results/ddo133_choices_design | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
array=${2:?Pass the array ID}
joint=$base/ddo133_joint_${3:?Pass the joint ID}
precision=$base/ddo133_precision_${4:?Pass the precision ID}
grep -Fxq DDO133_PRECISION_COMPLETE "$precision/COMPLETE"
grep -Fxq 2c5889f6335b14d5107bbce6c36e660226956acf "$precision/revision.txt"
grep -Fxq c56cfc0c721807bcb3f4df55af8a9ed8902a1e42 "$joint/revision.txt"
for p in "$joint" "$precision"; do
    (cd "$p"; sha256sum -c --status artifacts.sha256; sha256sum -c --status parents.sha256)
done
sha256sum "$precision/artifacts.sha256" > parents.sha256
sha256sum "$joint/artifacts.sha256" >> parents.sha256
for i in {0..3}; do
    d=$base/ddo133_field_${array}_$i
    grep -Fxq DDO133_FIELD_COMPLETE "$d/COMPLETE"
    (cd "$d"; sha256sum -c --status artifacts.sha256)
    sha256sum "$d/artifacts.sha256" >> parents.sha256
done
tail -n +2 parents.sha256 | cmp - "$precision/parents.sha256"
export MPLCONFIGDIR="$root/.mpl"
env -u LD_LIBRARY_PATH "$py" -B provenance/tools/test_ddo133_choices.py
srun --ntasks=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_choices.py "$base" "$array" "$joint/products" "$precision/products" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_CHOICES_COMPLETE > COMPLETE
