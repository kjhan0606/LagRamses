#!/bin/bash
#SBATCH --job-name=rar-d13-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_zoom_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo133_zoom_budget_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo133_zoom_budget.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/ddo133_zoom_budget_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
printf '%s\n' 'Read two existing z=0 DMO snapshots for resolution counts. No observed velocity data, dumps, or backups.' "free_bytes=$free" > output_policy.txt
cp "$0" job.sbatch
git -C "$repo" archive "$rev" provenance/tools/ddo133_zoom_budget.py | tar -xf -
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
if type module >/dev/null 2>&1; then module purge; fi
py=/home/kjhan/miniconda3/bin/python
for d in "$base/lcdm_z0_group205_zoom_contamination_shifted_1272778" "$base/lcdm_z0_group218_zoom_contamination_1273440"; do
    test -f "$d/COMPLETE"
done
cat > parents.sha256 <<EOF
87fbce2bb4af01eea30756aa31dffa98fc893c1924db3a0c2f546ded1d4e1585  $base/lcdm_z0_group205_zoom_contamination_shifted_1272778/summary.json
69be7554e0c7d2145d86870a3e818c85917469f060aec9282711aaa2b75bbbb1  $base/lcdm_z0_group218_zoom_contamination_1273440/summary.json
ddc50bec7b13f7c4fcdc1e68d17d9073a90ad3951dab737876b45c99b9e7a2fc  /gpfs/kjhan/RAR_QUMOND/runs/lcdm_z0_group205_zoom_1272151/output_00001/data_00001.h5
22914c4b3117fa3805cf6daf927f2ca1c0e5fdf3a892b8951e5540253b91a95f  /gpfs/kjhan/RAR_QUMOND/runs/lcdm_z0_group218_zoom_1272880/output_00001/data_00001.h5
EOF
sha256sum -c --status parents.sha256
srun --ntasks=1 --cpus-per-task=1 env -u LD_LIBRARY_PATH "$py" -B provenance/tools/ddo133_zoom_budget.py "$(dirname "$base")" products
sha256sum -c --status parents.sha256
sha256sum revision.txt output_policy.txt job.sbatch parents.sha256 products/* > artifacts.sha256
sha256sum -c --status artifacts.sha256
echo DDO133_ZOOM_BUDGET_COMPLETE > COMPLETE
