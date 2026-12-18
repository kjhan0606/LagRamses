#!/bin/bash
#SBATCH --job-name=rar-1672-warptest
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_warp_test_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/ngc1672_warp_test_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
out=/gpfs/kjhan/RAR_QUMOND/analysis/ngc1672_warp_test_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/ngc1672_warp_test.sbatch")
git -C "$repo" archive "$1" provenance/tools | tar xf -
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB provenance/tools/ngc1672_warp_test.py > test.log
sha256sum provenance/tools/{ngc1672_warp,ngc1672_warp_test,ddo154_fixed_field}.py test.log > artifacts.sha256
echo NGC1672_WARP_TEST_VERIFIED > COMPLETE
