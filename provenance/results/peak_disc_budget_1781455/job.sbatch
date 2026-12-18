#!/bin/bash
#SBATCH --job-name=rar-disc-budget
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_budget_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_budget_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/peak_disc_budget.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/analysis/peak_disc_budget_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
cp "$0" job.sbatch
echo "$revision" > revision.txt
for f in hi_profile_code.dat source_contract.json;do
    git -C "$repo" show "$revision:provenance/results/rar_ngc2403_fr02_recovery_20261108/gate512/$f" > "$f"
done
git -C "$repo" show "$revision:provenance/results/ngc2403_ml_newton_1284238/comparison.csv" > compiled.csv
git -C "$repo" show "$revision:provenance/results/peak_zoom_sparc_1775022/mass.json" > mass.json
git -C "$repo" show "$revision:provenance/tools/peak_disc_budget.py" > measure.py
sha256sum job.sbatch revision.txt *.dat *.json compiled.csv measure.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB measure.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 gas.csv summary.json > artifacts.sha256
echo DISC_BUDGET_MEASURED > COMPLETE
