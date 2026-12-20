#!/bin/bash
#SBATCH --job-name=rar-g434-risk
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_risk_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_risk_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/g434_risk.sbatch)
out=$base/analysis/g434_risk_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read Group 434 saved gas states only. No evolution or snapshots. Allow 1 GiB.' >policy.txt
show results/g434_verified_epoch_1791873/checkpoint.sha256 >early.sha256
show results/g434_q276_1793793/checkpoint.sha256 >late.sha256
show results/g434_verified_epoch_1791873/thermal.json >early.json
show results/g434_q276_1793793/summary.json >late.json
show results/g434_expand_1795351/gradients.csv >reference.csv
show tools/g434_risk.py >measure.py
show tools/lcdm_g205_spatial_refinement_z49.py >grid.py
sha256sum job.sbatch revision.txt policy.txt *.py *.json *.csv early.sha256 late.sha256 >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
early=$base/runs/qumond_g434_sources_1765639
late=$base/runs/qumond_g434_sources_1765640
( cd "$early";sha256sum --strict --status -c "$out/early.sha256"
  cd "$out"; "$py" -IsB measure.py 195 "$early/output_00005/data_00005.h5" ) &
pid=$!
sha256sum --strict --status -c late.sha256
"$py" -IsB measure.py 276 "$late/output_00006/data_00006.h5"
wait "$pid"
sha256sum --strict --status -c inputs.sha256
sha256sum *.py *.csv *.json job.sbatch *.txt early.sha256 late.sha256 inputs.sha256 >artifacts.sha256
echo G434_TWO_EPOCH_EXPANSION_CENSUS >COMPLETE
