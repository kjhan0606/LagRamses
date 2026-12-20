#!/bin/bash
#SBATCH --job-name=rar-parent-reach
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=9G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_reach_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_reach_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
module load python/3.11
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_parent_reach.sbatch)
[[ $2 =~ ^[0-9]+$ ]]
src=$base/analysis/peak_parent_taylor_$2
out=$base/analysis/peak_parent_reach_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "Failure at $LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
(cd "$src";grep -Fxq "PARENT_TAYLOR_VERIFIED $3" COMPLETE
 cmp job.sbatch <(show tools/peak_parent_taylor.sbatch)
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
for b in q l;do
    ln -s "$(realpath "$src/$b")" "$b"
    (cd "$b";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
cp "$src"/{pilot.tsv,summary.json,parents.txt,mode.txt,response.json,response.csv} .
cp "$src"/*.py .
show tools/peak_parent_reach.py >peak_parent_reach.py
sha256sum revision.txt job.sbatch *.py pilot.tsv response.csv response.json summary.json parents.txt mode.txt "$src/artifacts.sha256" \
    {q,l}/{inputs.sha256,artifacts.sha256,summary.json} >inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_parent_reach.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 parents.txt pilot.tsv mode.txt reach.csv reach.json >artifacts.sha256
echo "PARENT_REACH_VERIFIED $3" >COMPLETE
