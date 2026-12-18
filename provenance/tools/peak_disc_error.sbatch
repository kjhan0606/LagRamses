#!/bin/bash
#SBATCH --job-name=rar-disc-error
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_error_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_error_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/peak_disc_error.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
root=$base/analysis/peak_disc_error_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
cp "$0" job.sbatch
echo "$revision" > revision.txt
src=$base/analysis/peak_disc_spacing_1781435
(cd "$src";grep -Fxq DISC_SPACING_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$src"/{curves.csv,inputs/compiled.csv} .
for ml in 0.5 0.7;do
    git -C "$repo" show "$revision:provenance/results/ngc2403_table2_1751183/mesh_$ml.json" > mesh_$ml.json
done
git -C "$repo" show "$revision:provenance/tools/peak_disc_error.py" > measure.py
sha256sum job.sbatch revision.txt *.csv mesh_*.json measure.py > inputs.sha256
export OPENBLAS_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB measure.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo DISC_ERROR_MEASURED > COMPLETE
