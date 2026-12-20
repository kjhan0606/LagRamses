#!/bin/bash
#SBATCH --job-name=rar-p2-firegrid
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firegrid_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_firegrid_%j.err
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
cmp "$0" <(show tools/rar_p2_firegrid.sbatch)
out=$base/rar_p2_firegrid_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Native FIRE apertures. Ring selection and diagnostics. No target spectra, observed velocity maps, new snapshots or backups. 1 GiB budget.' >policy.txt
src=$base/rar_fire_native_1796999
ref=$base/rar_fire_nativerar_1797026
view=$base/rar_fire_nativeview_1797034
for dir in "$src" "$ref" "$view";do
    for h in inputs artifacts;do cmp "$dir/$h.sha256" <(show results/${dir##*/}/$h.sha256);done
    (cd "$dir";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
cp "$ref"/{reference.py,stencil.py,native.py,selection.csv} .
show results/rar_fire_nativefield_1797021/rings.csv >rings.csv
show results/rar_p2_firebias_1797066/components.csv >components.csv
show results/rar_p2_fireshape_1797074/metrics.csv >metrics.csv
cmp rings.csv "$base/rar_fire_nativefield_1797021/rings.csv"
cmp components.csv "$base/rar_p2_firebias_1797066/components.csv"
cmp metrics.csv "$base/rar_p2_fireshape_1797074/metrics.csv"
ln -s "$src"/m11?_native.npz .
show tools/rar_p2_firegrid.py >task.py
sha256sum *.py *.npz *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq SHAPE_GRID_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt grid.csv summary.csv >artifacts.sha256
echo SHAPE_GRID_VERIFIED >COMPLETE
