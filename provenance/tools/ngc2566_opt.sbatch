#!/bin/bash
#SBATCH --job-name=rar-ngc2566-opt
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc2566_opt_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc2566_opt_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/ngc2566_opt_$SLURM_JOB_ID
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/ngc2566_opt.sbatch)
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >"$out/FAILED"' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
mkdir inputs
for file in ngc2566_cgs_photometry/inputs.json phangs_v4_annuli/annuli.csv phangs_v4_annuli/sources.csv ngc2566_mass_1800941/limits.csv; do
 show "results/$file" >"inputs/${file##*/}"
done
show tools/ngc2566_opt.py >measure.py
sha256sum inputs/* >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB measure.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt measure.py summary.json inputs.sha256 >artifacts.sha256
echo OPTICAL_APERTURE_VERIFIED >COMPLETE
