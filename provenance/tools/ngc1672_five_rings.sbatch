#!/bin/bash
#SBATCH --job-name=rar-1672-five
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_five_rings_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_five_rings_%j.err
set -Eeuo pipefail
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
umask 077
rev=$1
parent=$2
[[ $parent =~ ^[0-9]+$ ]]
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
src=$base/ngc1672_intermediate_$parent
(cd "$src";grep -Fxq NGC1672_INTERMEDIATE_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
out=$base/ngc1672_five_rings_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/ngc1672_five_rings.sbatch")
for script in ngc1672_five_rings ngc1672_halo_bounds ngc1672_warp ngc2403_external_halo ngc2403_cpu512_radial_holdout; do
    git -C "$repo" show "$rev:provenance/tools/$script.py" >"$script.py"
done
mkdir flat warped
for case in flat warped; do cp "$src/$case/ring_fields.csv" "$case/"; done
cp "$src"/{comparison,witness}.json .
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum "$src"/artifacts.sha256 *.py {flat,warped}/ring_fields.csv {comparison,witness}.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB ngc1672_five_rings.py >fit.json
sha256sum inputs.sha256 revision.txt job.sbatch fit.json >artifacts.sha256
echo NGC1672_FIVE_RINGS_VERIFIED >COMPLETE
