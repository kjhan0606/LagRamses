#!/bin/bash
#SBATCH --job-name=rar-viva3-co
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/viva3_co_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/viva3_co_%j.err
set -Eeuo pipefail
umask 077
module purge
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
p=/home/kjhan/BackUP/rar
repo=$p/build/rar_qumond_amr_history_20261107
rev=$1
out=/gpfs/kjhan/RAR_QUMOND/analysis/viva3_co_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/vertico_three_co.sbatch")
echo "$rev" >revision.txt
r=provenance/results
git -C "$repo" archive "$rev" provenance/tools/{vertico_viva37,vertico_three_co,rar_wallaby_dr2_screen,rar_wallaby_mom0_geometry}.py "$r"/{viva37_1803469/summary.csv,viva37_1803469/artifacts.sha256,vertico_viva37_inputs/geometry.tsv,vertico_viva37_inputs/co.sha256} | tar xf -
(cd "$r/viva37_1803469"; grep '  summary.csv$' artifacts.sha256 | sha256sum --strict --status -c -)
d=$p/data/vertico/viva37/co
s=$p/data/mhongoose/w1_screen/s4g.csv
(cd "$d"; sha256sum --strict --status -c "$out/$r/vertico_viva37_inputs/co.sha256")
echo "335fcd9da6ff23c96b9671554bd98edbe8a719f9ffbde1a19acec81bf4da9357  $s" | sha256sum --strict --status -c -
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/vertico_three_co.py "$d" "$s"
sha256sum provenance/tools/*.py "$r"/*/* "$s" >inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 co_summary.csv co_geometries.csv >artifacts.sha256
echo VIVA3_CO_APERTURES_VERIFIED >COMPLETE
