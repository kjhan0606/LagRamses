#!/bin/bash
#SBATCH --job-name=rar-zoom-census-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_zoom_census_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_zoom_census_check_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/test_zoom_disc_particles.sbatch")
out=$base/analysis/rar_zoom_census_check_${SLURM_JOB_ID:?}
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools/{test_zoom_disc_particles,lcdm_zoom_halo_particles,ramses_snapshot_units}.py \
    provenance/results/lcdm_g434_enclosing_z99_1746560/reader_1746923/{effective.nml,reader_density_check.json} | tar xf -
sha256sum job.sbatch revision.txt provenance/tools/*.py provenance/results/lcdm_g434_enclosing_z99_1746560/reader_1746923/* > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
PYTHONPATH="$out/provenance/tools" env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB -m unittest -v test_zoom_disc_particles > result.txt 2>&1
grep -Fq 'OK' result.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 result.txt > artifacts.sha256
echo ZOOM_CENSUS_QUALIFICATION_VERIFIED > COMPLETE
