#!/bin/bash
#SBATCH --job-name=rar-p2-wallaby-optgeom
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_optgeom_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_wallaby_optgeom_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
native_job=$2
expected=${3:-19}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/rar_paper2_wallaby_optical_geometry.sbatch")
base=/gpfs/kjhan/RAR_QUMOND/analysis
parent=$base/rar_p2_wallaby_native_$native_job
(cd "$parent" && test -f COMPLETE && sha256sum --strict --status -c artifacts.sha256)
out=$base/rar_p2_wallaby_optgeom_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/rar_paper2_wallaby_optical_geometry.py provenance/results/rar_p2_wallaby_audit_1768732/map_audit.csv provenance/results/rar_p2_wallaby_counterparts_1768849/xsc_matches.csv | tar xf -
sha256sum provenance/tools/*.py provenance/results/*/*.csv "$parent"/{native_manifest,ancillary_manifest}.csv job.sbatch revision.txt > inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -B provenance/tools/rar_paper2_wallaby_optical_geometry.py provenance/results/rar_p2_wallaby_audit_1768732/map_audit.csv provenance/results/rar_p2_wallaby_counterparts_1768849/xsc_matches.csv "$parent/native_manifest.csv" "$parent/ancillary_manifest.csv" "$parent/products/native" "$parent/products/ancillary" --expected "$expected" > summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 geometry_summary.csv geometry_fits.csv stellar_profiles.csv summary.txt > artifacts.sha256
printf '%s\n' WALLABY_DR1_PAPER2_OPTICAL_GEOMETRY_COMPLETE > COMPLETE
