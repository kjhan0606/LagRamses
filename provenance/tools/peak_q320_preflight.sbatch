#!/bin/bash
#SBATCH --job-name=peak-q320-preflight
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_q320_preflight_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_q320_preflight_%j.err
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
cmp "$0" <(show tools/peak_q320_preflight.sbatch)
out=$base/peak_q320_preflight_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read-only examination of step 160 and preparation of two decks. No evolution.' >policy.txt
pin=91845fdcd8972e10a80d76be1a19c969cf8f7b46
root=/gpfs/kjhan/RAR_QUMOND/runs/peak_q320_1789313
prior=/gpfs/kjhan/RAR_QUMOND/runs/peak_calibrated_segment_1782466
(cd "$root";sha256sum --strict --status -c inputs.sha256 approved.sha256)
(cd "$prior";grep -Fxq REFERENCE_DUAL_L14_SEGMENT_VERIFIED COMPLETE;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
cmp "$root"/effective.nml /gpfs/kjhan/RAR_QUMOND/runs/peak_q320_1796032/effective.nml
cp "$root"/{effective.nml,parent.json} .
cmp parent.json "$prior/summary.json"
ln -s "$prior/output_00002" .
show tools/peak_q320_preflight.py >task.py
show tools/peak_q320_boundary.py >boundary.py
show tools/peak_q320_split.sbatch >split.sbatch
show tools/peak_q320_guard.py >guard.py
git -C "$repo" show "$pin:provenance/tools/peak_dual_segment.py" >original.py
git -C "$repo" show "$pin:provenance/tools/peak_q320.sbatch" >original.sbatch
cmp "$root/job.sbatch" original.sbatch
for script in split.sbatch original.sbatch;do
   bash -n "$script"
   sed -n '/^export OPENBLAS_NUM_THREADS/,/^.*> launcher.log/p' "$script" >"$script.launch"
done
cmp original.sbatch.launch split.sbatch.launch
sha256sum task.py *.sbatch guard.py boundary.py original.py revision.txt parent.json effective.nml policy.txt "$prior/full.sha256" >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB guard.py test "$prior" >guard.json
"$py" -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq SPLIT_PREFLIGHT_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt guard.json guard.py boundary.py split.sbatch audit*.py step*.nml >artifacts.sha256
echo PEAK_SPLIT_READY >COMPLETE
