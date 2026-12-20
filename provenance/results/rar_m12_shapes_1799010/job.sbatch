#!/bin/bash
#SBATCH --job-name=rar-m12-shapes
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_m12_shapes_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_m12_shapes_%j.err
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
cmp "$0" <(show tools/rar_m12_shapes.sbatch)
out=$base/rar_m12_shapes_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Compare two external dark matter profiles against 36 disc models. No particle or observational velocity reads. 1 GiB disk budget.' >policy.txt
show tools/rar_m12_shapes.py >task.py
d=$base/rar_m12_discs_1798997
grep -Fxq M12_DISC_GRID_VERIFIED "$d/COMPLETE"
grep -Fxq f8df371e374ef66136e16c246342aa5ed59df506 "$d/revision.txt"
cmp "$d/task.py" <(show tools/rar_m12_discs.py)
(cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$d"/{grid.csv,discs.npz} .
cp "$d/artifacts.sha256" parent.sha256
show tools/rar_m12_transfer.py |sed '/^check()$/,$d' >kernels.py
for i in 0 1;do
    d=$base/rar_m12_transfer_1798953_$i
    grep -Fxq M12_NGC5105_VERIFIED "$d/COMPLETE"
    grep -Fxq 22678c1a8b8888e73a700334c37f5095545cfbc0 "$d/revision.txt"
    cmp "$d/task.py" <(show tools/rar_m12_transfer.py)
    (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    cp "$d/cyl.npz" "cyl$i.npz"
    cp "$d/enclosed.npz" "enclosed$i.npz"
    cp "$d/host.json" "host$i.json"
    cp "$d/rings.csv" "rings$i.csv"
    cp "$d/artifacts.sha256" "transfer$i.sha256"
done
export MPLCONFIGDIR="$out/.mpl"
sha256sum *.py *.txt job.sbatch parent.sha256 transfer*.sha256 *.npz *.csv *.json >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M12_SHAPES_VERIFIED progress.txt
sha256sum *.py *.txt job.sbatch inputs.sha256 parent.sha256 transfer*.sha256 profiles.csv stats.csv ranges.csv shapes.png shapes.pdf >artifacts.sha256
echo M12_SHAPES_VERIFIED >COMPLETE
