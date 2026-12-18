#!/bin/bash
#SBATCH --job-name=rar-cloud-sampling
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_sampling_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cloud_sampling_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/peak_cloud_sampling_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_cloud_sampling.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
for f in peak_dual_l14_1776485/rank_0.log peak_zoom_sparc_1775022/budget.tsv;do
    git -C "$repo" show "$1:provenance/results/$f" > "${f##*/}"
    git -C "$repo" show "$1:provenance/results/${f%/*}/artifacts.sha256" | grep -F "  ${f##*/}" |sha256sum -c -
done
for id in 1776473 1776581;do
    rev=$(git -C "$repo" show "$1:provenance/results/peak_dual_birth_$id/revision.txt")
    for module in particles sinks clouds;do
        git -C "$repo" show "$rev:patch/lagRamses/qumond_composite_$module.f90" > "${id}_$module.f90"
    done
done
for module in particles sinks clouds;do cmp "1776473_$module.f90" "1776581_$module.f90";done
grep -Fq 'cloud overlaps a leaf wider than its fixed width' 1776581_clouds.f90
git -C "$repo" show "$1:provenance/tools/peak_cloud_sampling.py" > measure.py
sha256sum measure.py rank_0.log budget.tsv *.f90 > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -IsB measure.py > summary.json
sha256sum --strict -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 measure.py budget.tsv summary.json response.tsv > artifacts.sha256
echo CLOUD_SAMPLING_VERIFIED > COMPLETE
