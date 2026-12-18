#!/bin/bash
#SBATCH --job-name=rar-cloud-margin
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=4G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_margin_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_margin_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_cloud_margin_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_cloud_margin.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
git -C "$repo" show "$1:provenance/results/qumond_widthfine_1756448/parents.sha256" > parents.sha256
sha256sum --strict -c parents.sha256
for f in peak_cloud_cover peak_cloud_margin qumond_remap_fft qumond_remap_source qumond_timefields paired_composite;do
    git -C "$repo" show "$1:provenance/tools/$f.py" > "$f.py"
done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -EB peak_cloud_margin.py > records.txt
sha256sum --strict -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 *.py records.txt > artifacts.sha256
echo CLOUD_MARGIN_VERIFIED > COMPLETE
