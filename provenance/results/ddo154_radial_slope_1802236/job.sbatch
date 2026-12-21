#!/bin/bash
#SBATCH --job-name=rar-ddo154-slope
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_slope_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ddo154_slope_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $2 =~ ^[0-9]+$ ]]
source_run=$base/ddo154_speed_scale_$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ddo154_radial_slope.sbatch")
(cd "$source_run"; grep -Fxq DDO154_SPEED_SHAPE_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
out=$base/ddo154_radial_slope_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$source_run"/{rings.csv,scores.csv} .
git -C "$repo" show "$rev:provenance/tools/ddo154_radial_slope.py" >ddo154_radial_slope.py
sha256sum "$source_run/artifacts.sha256" rings.csv scores.csv >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB ddo154_radial_slope.py
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch ddo154_radial_slope.py slopes.csv >artifacts.sha256
echo DDO154_RADIAL_SLOPE_VERIFIED >COMPLETE
