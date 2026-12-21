#!/bin/bash
#SBATCH --job-name=rar-ddo154-triplets
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_triplets_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_triplets_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/ddo154_triplets_$SLURM_JOB_ID
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ddo154_triplet_reductions.sbatch)
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
show results/ddo154_speed_scale_1801968/rings.csv >rings.csv
show results/bimond_ddo154_disc_1801790/3/curves.csv >curves.csv
show results/ddo154_observed_1778230/iorio.txt >iorio.txt
show results/ddo154_things_feature_20261203/summary.json >things.json
show results/ddo154_things_inclination_20261203/summary.json >inclination.json
for s in ddo154_triplet_reductions ngc2403_radial_contrast;do show tools/$s.py >"$s.py"; done
sha256sum rings.csv curves.csv iorio.txt things.json inclination.json *.py >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB ddo154_triplet_reductions.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt triplets.csv >artifacts.sha256
echo DDO154_TWO_REDUCTION_CONTRASTS_VERIFIED >COMPLETE
