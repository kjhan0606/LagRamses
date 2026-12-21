#!/bin/bash
#SBATCH --job-name=rar-n4654-outer-co
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc4654_outer_co_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc4654_outer_co_%j.err
set -Eeuo pipefail
umask 077
module purge
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
rev=$1
out=/gpfs/kjhan/RAR_QUMOND/analysis/ngc4654_outer_co_$SLURM_JOB_ID
d=$root/data/phangs_alma/ngc4654
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/ngc4654_outer_co.sbatch")
echo "$rev" >revision.txt
r=provenance/results
for entry in ngc4654_outer_line_1803595/{outer_sites.csv,artifacts.sha256} ngc4654_phangs_inputs/maps.sha256; do
 git -C "$repo" show "$rev:$r/$entry" >"${entry##*/}.input"
done
grep '  outer_sites.csv$' artifacts.sha256.input | sed 's/outer_sites.csv$/outer_sites.csv.input/' | sha256sum --strict --status -c -
(cd "$d"; sha256sum --strict --status -c "$out/maps.sha256.input")
git -C "$repo" show "$rev:provenance/tools/ngc4654_outer_co.py" >measure.py
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
srun env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB measure.py "$d" outer_sites.csv.input
sha256sum "$d"/*.fits *.input >inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt measure.py outer_co.csv >artifacts.sha256
echo NGC4654_OUTER_CO_VERIFIED >COMPLETE
