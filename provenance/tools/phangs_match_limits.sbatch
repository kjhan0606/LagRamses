#!/bin/bash
#SBATCH --job-name=rar-phangs-limits
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/phangs_limits_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/phangs_limits_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/phangs_limits_$SLURM_JOB_ID
rev=$1
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/phangs_match_limits.sbatch)
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
echo "$rev" >revision.txt
cp "$0" job.sbatch
for s in phangs_ring_screen phangs_match_limits vla_angst_metadata; do show tools/$s.py >$s.py; done
for t in sources annuli; do show results/phangs_v4_annuli/$t.csv >$t.csv; done
show results/phangs_rings_1802256/counts.csv >counts_0.csv
show results/phangs_rings_1800866/counts.csv >counts_6.csv
sha256sum *.py *.csv >inputs.sha256
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
srun /home/kjhan/miniconda3/bin/python -EsB phangs_match_limits.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 limits.csv >artifacts.sha256
echo PHANGS_TWO_PAIR_LIMITS_VERIFIED >COMPLETE
