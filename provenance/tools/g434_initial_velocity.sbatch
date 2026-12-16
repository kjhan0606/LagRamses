#!/bin/bash
#SBATCH --job-name=rar-g434-initial-vel
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:06:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_initial_velocity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_initial_velocity_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g434_initial_velocity.sbatch")
l=$base/initial_conditions/lcdm_g434_enclosing_z99_1746560/ics/level_008
q=$base/initial_conditions/qumond_g434_zoom_ic_1763070/zoom/ics/level_008
dest=$base/analysis/g434_initial_velocity_$SLURM_JOB_ID
mkdir "$dest"
cd "$dest"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
git -C "$repo" archive "$rev" provenance/tools | tar xf -
sha256sum "$l"/{ic_deltab,ic_refmap,ic_velb{x,y,z}} "$q"/{ic_deltab,ic_refmap,ic_velb{x,y,z}} \
    job.sbatch revision.txt provenance/tools/g434_initial_velocity.py > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u PYTHONPATH -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -sB \
    provenance/tools/g434_initial_velocity.py "$l" "$q" velocity.json
sha256sum --strict --status -c inputs.sha256
sha256sum velocity.json inputs.sha256 > artifacts.sha256
printf '%s\n' G434_INITIAL_GRAFIC_VELOCITY_VERIFIED > COMPLETE
