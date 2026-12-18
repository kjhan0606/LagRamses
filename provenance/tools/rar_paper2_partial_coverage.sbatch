#!/bin/bash
#SBATCH --job-name=rar-p2-partial-cover
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_partial_cover_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_partial_cover_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
src=$base/rar_p2_dr2h_profiles_1773173
out=$base/rar_p2_partial_cover_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/rar_paper2_partial_coverage.sbatch")
(cd "$src"; grep -Fxq WALLABY_DR2H_OPTICAL_PROFILES_COMPLETE COMPLETE; sha256sum --strict --status -c artifacts.sha256 inputs.sha256 retrieval.sha256)
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
printf '%s\n' "$1" > revision.txt
for name in rar_paper2_partial_coverage rar_paper2_wallaby_optical_geometry; do git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"; done
cp "$src"/{native_manifest.csv,ancillary_manifest.csv} .
git -C "$repo" show "$1:provenance/results/rar_p2_dr2h_optical_1769304/merged_audit.csv" > merged_audit.csv
sha256sum job.sbatch revision.txt *.py native_manifest.csv ancillary_manifest.csv merged_audit.csv > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB rar_paper2_partial_coverage.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt coverage.csv summary.json > artifacts.sha256
echo DR2_PARTIAL_COVERAGE_VERIFIED > COMPLETE
