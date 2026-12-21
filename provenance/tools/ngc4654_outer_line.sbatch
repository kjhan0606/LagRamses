#!/bin/bash
#SBATCH --job-name=rar-4654-ha-outer
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/outer_line_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/outer_line_%j.err
set -Eeuo pipefail
umask 077
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
p=/home/kjhan/BackUP/rar
repo=$p/build/rar_qumond_amr_history_20261107
d=/gpfs/kjhan/RAR_QUMOND/analysis/outer_line_$SLURM_JOB_ID
mkdir "$d"
cd "$d"
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$1:provenance/tools/ngc4654_outer_line.sbatch")
echo "$1" > revision.txt
git -C "$repo" archive "$1" provenance/tools/{ngc4654_outer_line,virgo_muse_footprints,rar_wallaby_dr2_screen,rar_wallaby_mom0_geometry,vertico_viva37}.py provenance/results/{vertico_viva37_inputs/geometry.tsv,virgo_muse_inputs/NGC4654_muse.csv} | tar xf -
a=$p/data/vertico/viva37/halpha/VCC1987.tar.gz
s=$p/data/mhongoose/w1_screen/s4g.csv
echo "a9532c3ce5defce83729124ff9bb11c36d91d0d0f49877b62653f9d3757b8e30  $a" > inputs.sha256
echo "335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357  $s" >> inputs.sha256
sha256sum provenance/tools/*.py provenance/results/*/* >>inputs.sha256
sha256sum --strict --status -c inputs.sha256
tmp=$(mktemp -d "${TMPDIR:-/tmp}/outer_line.XXXXXXXX")
trap 'rm -f "$tmp/net.fits"; rmdir "$tmp"' EXIT
tar xOzf "$a" VCC1987/VCC1987_Halpha-net.fits >"$tmp/net.fits"
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/ngc4654_outer_line.py "$tmp/net.fits" "$s"
sha256sum revision.txt job.sbatch inputs.sha256 outer_sites.csv > artifacts.sha256
echo OUTER_LINE_VERIFIED > COMPLETE
