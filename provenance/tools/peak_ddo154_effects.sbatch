#!/bin/bash
#SBATCH --job-name=rar-ddo-effects
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_ddo154_effects_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_ddo154_effects_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show peak_ddo154_effects.sbatch)
test "$#" = 3
out=$base/analysis/peak_ddo154_effects_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "Failure at $LINENO" > FAILED' ERR
test "$(df -Pk . | awk 'NR==2 {print $4}')" -gt 1048576
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_ddo154_effects.py > plot.py
copy_run(){
    [[ $1 =~ ^[0-9]+$ ]]
    local src=$base/analysis/peak_ddo154_rings_$1
    (cd "$src";grep -Fxq DDO154_STATIC_RINGS_MEASURED COMPLETE
     cmp job.sbatch <(show peak_ddo154_rings.sbatch)
     cmp rings.py <(show peak_ddo154_rings.py)
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$src/measurement.json" "$2.json"
    sha256sum "$src/artifacts.sha256" >> inputs.sha256
}
copy_run "$2" spacing
copy_run "$3" geometry
sha256sum plot.py job.sbatch revision.txt spacing.json geometry.json >>inputs.sha256
export MPLCONFIGDIR=$out/mpl OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -IsB plot.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 effects.{png,pdf,csv,json} >artifacts.sha256
echo DDO154_FORCE_COMPARISON_VERIFIED >COMPLETE
