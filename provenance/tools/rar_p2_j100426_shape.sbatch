#!/bin/bash
#SBATCH --job-name=rar-p2-jshape
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_j100426_shape_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_j100426_shape_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_p2_j100426_shape.sbatch")
out=/gpfs/kjhan/RAR_QUMOND/analysis/rar_p2_j100426_shape_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{rar_p2_j100426_shape,rar_paper2_wallaby_nfw}.py provenance/results/{rar_p2_wallaby_audit_1768732/map_audit.csv,rar_p2_j100426_1778614,rar_p2_wallaby_nfw_1769197/hmf.csv} | tar xf -
(cd provenance/results/rar_p2_j100426_1778614;sha256sum --strict --status -c artifacts.sha256)
git -C "$repo" show "$rev:provenance/results/rar_p2_wallaby_nfw_1769197/artifacts.sha256" | grep '  hmf.csv$' | (cd provenance/results/rar_p2_wallaby_nfw_1769197;sha256sum --strict --status -c -)
sha256sum job.sbatch revision.txt provenance/tools/*.py provenance/results/*/*.csv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB provenance/tools/rar_p2_j100426_shape.py > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt *.csv summary.txt > artifacts.sha256
echo J100426_FLAG4_SHAPE > COMPLETE
