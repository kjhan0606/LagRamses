#!/bin/bash
#SBATCH --job-name=rar-p2-recoveryfig
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_recoveryfig_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_recoveryfig_%j.err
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
cmp "$0" <(show tools/rar_p2_recoveryfig.sbatch)
out=$base/rar_p2_recoveryfig_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind comparison across WALLABY targets. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_p2_recover_1796384
cmp "$src/artifacts.sha256" <(show results/rar_p2_recover_1796384/artifacts.sha256)
(cd "$src";grep -Fxq BLIND_RECOVERY_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$src"/{scores.npz,joint.csv} .
show tools/rar_p2_recoveryfig.py >task.py
sha256sum task.py scores.npz *.csv revision.txt job.sbatch policy.txt "$src/artifacts.sha256" >inputs.sha256
export MPLCONFIGDIR=$out/mpl
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq MOCK_FIGURE_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt recovery.png recovery.pdf paired.csv >artifacts.sha256
echo MOCK_FIGURE_VERIFIED >COMPLETE
