#!/bin/bash
#SBATCH --job-name=rar-dmpair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=20G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_dmpair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_dmpair_%j.err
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
cmp "$0" <(show tools/rar_fire_dmpair.sbatch)
out=$base/rar_fire_dmpair_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read pinned dark matter IDs from two FIRE-2 snapshots in memory. No new simulation, snapshots, observed velocities or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_dmpair.py >task.py
d=$base/rar_fire_series_1797976_2
grep -Fxq FIRE_SERIES_VERIFIED "$d/COMPLETE"
for name in inputs artifacts;do cmp "$d/$name.sha256" <(show results/rar_fire_series_1797976_2/$name.sha256);done
(cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$d"/{native.py,reference.py,stencil.py,remote.py,host.json,summary.json,old.tsv,times.txt,moments.csv} .
ln -s "$d/cells.npz" .
p=$base/rar_fire_m11btime_1799429
grep -Fxq M11B_TIME_VERIFIED "$p/COMPLETE"
grep -Fxq 17c1dbaa1a670f590ffa5a3de5d91f5d8c847d01 "$p/revision.txt"
(cd "$p";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$p"/{fields,evolution}.csv .
cp "$p/ranges.tsv" checked.tsv
show tools/rar_m11b_response.py |sed '/^check()$/,$d' >response.py
sha256sum *.py *.csv *.npz *.txt *.tsv *.json job.sbatch "$p/artifacts.sha256" >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq M11B_ID_VERIFIED progress.txt
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 progress.txt ranges.tsv sampling.csv >artifacts.sha256
echo M11B_ID_VERIFIED >COMPLETE
