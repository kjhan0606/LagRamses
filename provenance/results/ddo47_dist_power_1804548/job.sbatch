#!/bin/bash
#SBATCH --job-name=d47-distance-power
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_dist_power_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo47_dist_power_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo47_dist_power_$SLURM_JOB_ID
rev=$1
mkdir "$out"
cd "$out"
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo47_distance_power.sbatch)
cp "$0" job.sbatch
echo "$rev" >revision.txt
for n in rar_convex rar_convex_pair rar_vpower ddo47_distance_power; do show "tools/$n.py" >"$n.py"; done
show results/rar_vstrict_1760465/fits.json >fits.json
echo '2a6b4318b37c48d1bde50eebd832159b7586dc75f82e4dc98033850806470149  fits.json' >input.sha256
sha256sum --strict --status -c input.sha256
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB ddo47_distance_power.py
sha256sum *.py job.sbatch revision.txt input.sha256 feasible_haloes.json joint.csv >artifacts.sha256
echo DDO47_DISTANCE_POWER_VERIFIED >COMPLETE
