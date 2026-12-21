#!/bin/bash
#SBATCH --job-name=rar-virgo-muse
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/virgo_muse_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/virgo_muse_%j.err
set -Eeuo pipefail
umask 077
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
p=/home/kjhan/BackUP/rar
repo=$p/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/virgo_muse_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$1:provenance/tools/virgo_muse_footprints.sbatch")
r=provenance/results
git -C "$repo" archive "$1" provenance/tools/{virgo_muse_footprints,rar_wallaby_dr2_screen,rar_wallaby_mom0_geometry,vertico_viva37}.py "$r"/{virgo_muse_inputs,vertico_viva37_inputs/geometry.tsv,viva37_1803469/summary.csv} | tar xf -
echo "$1" > revision.txt
s=$p/data/mhongoose/w1_screen/s4g.csv
echo "335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357  $s" | sha256sum --status --strict -c -
sha256sum provenance/tools/*.py "$r"/*/* "$s" > inputs.sha256
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/virgo_muse_footprints.py "$s"
sha256sum summary.csv trials.csv job.sbatch revision.txt inputs.sha256 > artifacts.sha256
echo MUSE_FOOTPRINTS_VERIFIED > COMPLETE
