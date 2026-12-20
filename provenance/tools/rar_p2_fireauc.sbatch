#!/bin/bash
#SBATCH --job-name=rar-p2-fireauc
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fireauc_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_fireauc_%j.err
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
cmp "$0" <(show tools/rar_p2_fireauc.sbatch)
out=$base/rar_p2_fireauc_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'AUC and pressure support across all compatible maps. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_p2_firefit_1796948
cmp "$src/artifacts.sha256" <(show results/rar_p2_firefit_1796948/artifacts.sha256)
(cd "$src";grep -Fxq HALO_SCORES_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$src"/{summary.csv,stats.npz} .
prev=$base/rar_p2_firebank_1796931
cmp "$prev/artifacts.sha256" <(show results/rar_p2_firebank_1796931/artifacts.sha256)
(cd "$prev";grep -Fxq FIRE_BANK_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
for f in "$prev"/{pairs.csv,limits.csv,force.npz,operator.npz,DR1-draws.npz,DR1-contract.json,DR1_stellar.csv,m11i.npz,m11e.npz,m11i.json,m11e.json,spectra.npz};do ln -s "$f" .; done
show tools/rar_p2_fireauc.py >task.py
sha256sum task.py *.npz *.json *.csv revision.txt job.sbatch policy.txt "$src/artifacts.sha256" >inputs.sha256
export MPLCONFIGDIR=$out/mpl
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq HALO_AUC_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt intervals.csv pressure.csv cut.csv comparison.png comparison.pdf >artifacts.sha256
echo HALO_AUC_VERIFIED >COMPLETE
