#!/bin/bash
#SBATCH --job-name=rar-six-gas
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=3G
#SBATCH --time=00:08:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/six_gas_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/six_gas_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/six_gas_$SLURM_JOB_ID
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/six_gas.sbatch)
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/peak_z9_pair.sh >pair.sh
bash pair.sh "$repo" "$base"
show tools/lcdm_g205_spatial_refinement_z49.py >lcdm_g205_spatial_refinement_z49.py
show results/peak_reference_zoom_1781057/pilot.tsv >pilot.tsv
show results/peak_parent_growth_1798821/apertures.csv >apertures.csv
show tools/six_gas.py >measure.py
export MPLCONFIGDIR="$out/mpl"
/home/kjhan/miniconda3/bin/python -sB measure.py
sha256sum q/logs.sha256 l/logs.sha256 >parents.sha256
sha256sum parents.sha256 job.sbatch revision.txt pair.sh pilot.tsv apertures.csv *.py columns.npz six_gas.pdf six_gas.png map.json >artifacts.sha256
echo SIX_COMMON_GAS_REGIONS_VERIFIED >COMPLETE
