#!/bin/bash
#SBATCH --job-name=rar-z9-rank
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_rank_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_rank_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_rank.sbatch)
out=$base/analysis/peak_z9_rank_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
export MPLCONFIGDIR="$out/mpl"
show tools/peak_z9_rank.py >task.py
echo "Read archived centres only. No evolution or snapshots. 512 MiB allowance." >policy.txt
mkdir peaks match
for spec in peaks:peak_z9_peaks_1798823 match:peak_match9_1798834;do
  dest=${spec%:*}
  src=${spec#*:}
  if [[ $dest == peaks ]];then files=(catalogue.npz);else files=(summary.json z9q_l.csv controls.npz);fi
  for f in "${files[@]}";do
    show "results/$src/$f" >"$dest/$f"
    (cd "$dest";show "results/$src/artifacts.sha256"|awk -v f="$f" '$2==f'|sha256sum --strict --status -c -)
  done
done
show results/peak_z9_proximity_1800140/summary.json >previous.json
sha256sum job.sbatch revision.txt policy.txt previous.json task.py peaks/* match/* >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 summary.json >artifacts.sha256
echo Z9_RANK_VERIFIED >COMPLETE
