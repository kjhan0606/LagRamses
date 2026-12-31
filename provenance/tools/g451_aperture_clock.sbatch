#!/bin/bash
#SBATCH --job-name=rar-g451-aperture-dist
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_aperture_dist_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_aperture_dist_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
src=$base/analysis/g451_aperture_history_1898905
rev=$1
[[ $# == 1 && $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g451_aperture_clock.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
out=$base/analysis/g451_aperture_dist_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
grep -Fxq 'G451_APERTURES_VERIFIED step621' "$src/COMPLETE"
cp "$src/history.json" "$src/series.npz" .
cat >measurements.sha256 <<'HASHES'
801f02836c8ec8264bb838a47b2f94b5ea075c0844d6d9345809cea507e4071d  history.json
6c0cb63b0144985901a12357d7312393512c6920873d0fe5b31121da01fef2a5  series.npz
HASHES
sha256sum --strict --status -c measurements.sha256
show results/g451_aperture_clock_1911243/comparison.json >comparison.json
show tools/g451_aperture_clock.py >g451_aperture_clock.py
module purge
unset PYTHONOPTIMIZE PYTHONHOME PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sha256sum job.sbatch revision.txt measurements.sha256 comparison.json g451_aperture_clock.py >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB g451_aperture_clock.py >distribution.json
sha256sum --strict --status -c inputs.sha256 measurements.sha256
sha256sum inputs.sha256 distribution.json >artifacts.sha256
echo G451_APERTURE_DISTRIBUTION_VERIFIED >COMPLETE
