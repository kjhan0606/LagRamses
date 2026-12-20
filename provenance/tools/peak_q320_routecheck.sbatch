#!/bin/bash
#SBATCH --job-name=peak-q320-routecheck
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=2G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_q320_routecheck_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_q320_routecheck_%j.err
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
cmp "$0" <(show tools/peak_q320_routecheck.sbatch)
out=$base/peak_q320_routecheck_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read the original QUMOND snapshot. Tiny temporary header fixtures only. No simulation or new dump.' >policy.txt
show tools/peak_q320_routecheck.py >task.py
show tools/peak_q320_route.py >peak_q320_route.py
for name in peak_calibrated_lsegment peak_calibrated_segment_compare;do
  show tools/$name.sbatch >$name.sbatch
  bash -n "$name.sbatch"
done
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB peak_q320_route.py 1789254 160 >q_route.txt
read -r q num measured first <q_route.txt
test "$num" = 00002
test "$q" -ef /gpfs/kjhan/RAR_QUMOND/runs/peak_calibrated_segment_1782466
sha256sum job.sbatch revision.txt policy.txt *.py peak*.sbatch "$q"/{artifacts,full}.sha256 >inputs.sha256
"$py" -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq ROUTE_CHECKED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt q_route.json tests.json >artifacts.sha256
echo ROUTE_CHECKED >COMPLETE
