#!/bin/bash
#SBATCH --job-name=rar-p2-hicentre
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hicentre_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hicentre_%j.err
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
cmp "$0" <(show tools/rar_p2_hicentre.sbatch)
out=$base/rar_p2_hicentre_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind comparison across WALLABY targets. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_p2_hilight_1796929
for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/rar_p2_hilight_1796929/$h.sha256);done
(cd "$src";grep -Fxq HALO_LIGHT_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
for x in "$src"/{DR1_counts,DR2H_counts,DR1_images,*.py,*.json,*.npz,*.csv};do
   [[ ${x##*/} == task.py ]] || ln -s "$x" .
done
show tools/rar_p2_hicentre.py >task.py
show tools/rar_p2_hitransfer.py |sed '/^def score(row)/,$d' >predict.py
sha256sum *.py *.npz *.csv *.json revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq CENTRE_LIGHT_VERIFIED progress.txt
sha256sum task.py predict.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt counts.csv centre.npz >artifacts.sha256
echo CENTRE_LIGHT_VERIFIED >COMPLETE
