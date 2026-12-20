#!/bin/bash
#SBATCH --job-name=rar-p2-hisupport
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hisupport_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_hisupport_%j.err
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
cmp "$0" <(show tools/rar_p2_hisupport.sbatch)
out=$base/rar_p2_hisupport_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Blind comparison across WALLABY targets. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_p2_hilight_1796929
ref=$base/rar_p2_hifamily_1796876
for dir in "$src" "$ref";do
    for h in inputs artifacts;do cmp "$dir/$h.sha256" <(show results/${dir##*/}/$h.sha256);done
    (cd "$dir";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
cp "$src"/{support.csv,halo.npz,operator.npz,force.npz,DR1-contract.json,DR1-draws.npz,enclosed.npz,host.json,m11e.npz,m11i.npz,m11e.json,m11i.json,stellar.csv,fixed.py} .
cp "$ref"/family.npz .
show tools/rar_p2_hisupport.py >task.py
sha256sum *.npz *.csv *.json *.py revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq HI_SUPPORT_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt exclusions.csv selection.csv >artifacts.sha256
echo HI_SUPPORT_VERIFIED >COMPLETE
