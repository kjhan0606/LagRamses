#!/bin/bash
#SBATCH --job-name=rar-p2-hifamily
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hifamily_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hifamily_%j.err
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
cmp "$0" <(show tools/rar_p2_hifamily.sbatch)
out=$base/rar_p2_hifamily_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind comparison across WALLABY targets. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_p2_hinull_1796756
show results/rar_p2_hinull_1796756/inputs.sha256 >source.sha256
cmp source.sha256 "$src/inputs.sha256"
grep -Fxq HI_PROJECTION_VERIFIED "$src/COMPLETE"
cp "$src"/{bank,screened,conditional,mixtures,original,held}.npz .
cp "$src"/stress.py .
grep -E '  (stress.py|[a-z]+.npz)$' source.sha256 >selected.sha256
test "$(wc -l <selected.sha256)" = 7
sha256sum --strict --status -c selected.sha256
show tools/rar_p2_hifamily.py >task.py
sha256sum *.py *.npz source.sha256 selected.sha256 revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq HI_FAMILY_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt family.npz >artifacts.sha256
echo HI_FAMILY_VERIFIED >COMPLETE
