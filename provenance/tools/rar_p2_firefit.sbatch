#!/bin/bash
#SBATCH --job-name=rar-p2-firefit
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firefit_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firefit_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
ulimit -c 0
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_p2_firefit.sbatch)
out=$base/rar_p2_firefit_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Common-support spectral tests on seven WALLABY maps. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_p2_firebank_1796931
cmp "$src/artifacts.sha256" <(show results/rar_p2_firebank_1796931/artifacts.sha256)
(cd "$src";grep -Fxq FIRE_BANK_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$src"/{pairs.csv,spectra.npz} .
show results/rar_p2_hpower_1796911/summary.csv >pilot.csv
show results/rar_p2_halos_1796883/rates.csv >prior.csv
show tools/rar_p2_firefit.py >task.py
sha256sum task.py pairs.csv spectra.npz pilot.csv prior.csv revision.txt job.sbatch policy.txt "$src/artifacts.sha256" >inputs.sha256
export MPLCONFIGDIR=$out/mpl
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq HALO_SCORES_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt summary.csv transfer.csv stats.npz >artifacts.sha256
echo HALO_SCORES_VERIFIED >COMPLETE
