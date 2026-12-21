#!/bin/bash
#SBATCH --job-name=rar-spin-blocks
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_spin_regions_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_spin_regions_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset PYTHONHOME PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
root=/gpfs/kjhan/RAR_QUMOND/analysis
rev=${1:?revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/zoom_spin_regions.sbatch)
out=$root/zoom_spin_regions_${SLURM_JOB_ID:?}
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
show tools/zoom_spin_regions.py >zoom_spin_regions.py
ref=zoom_spin_evolved_1805341
cmp "$root/$ref/artifacts.sha256" <(show "results/$ref/artifacts.sha256")
(cd "$root/$ref";grep -Fxq ZOOM_SPIN_EVOLVED_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256)
ln -s "$root/$ref/sites.npz" .
show results/"$ref"/evolution.csv >evolution.csv
grep -E '  (sites.npz|evolution.csv)$' "$root/$ref/artifacts.sha256" >inputs.sha256
sha256sum --strict --status -c inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB zoom_spin_regions.py >summary.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 job.sbatch revision.txt zoom_spin_regions.py blocks.csv summary.txt >artifacts.sha256
echo SPIN_REGIONS_VERIFIED >COMPLETE
