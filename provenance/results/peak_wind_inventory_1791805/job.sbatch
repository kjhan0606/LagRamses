#!/bin/bash
#SBATCH --job-name=rar-wind-z
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_wind_inventory_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_wind_inventory_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_wind_inventory.sbatch")
root=$base/analysis/peak_wind_inventory_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_return_precision.py" >precision.py
git -C "$repo" show "$rev:provenance/tools/peak_wind_inventory.py" >scan.py
git -C "$repo" show "$rev:provenance/results/peak_qmpi_check_1791798/precision.json" >previous.json
for sample in peak_qpp_early_l_1790530 peak_qpp_early_q_1790529 peak_qmpi_1791797;do
    git -C "$repo" show "$rev:provenance/results/$sample/inputs.sha256" |grep -E '  ssp/(phase0_yields.dat|history.nml)$' |sort > "$sample.txt"
    test "$(wc -l < "$sample.txt")" -eq 2
    cmp peak_qpp_early_l_1790530.txt "$sample.txt"
done
src=$base/runs/peak_qmpi_1791797
(cd "$src";sha256sum --strict --status -c "$root/peak_qmpi_1791797.txt")
/home/kjhan/miniconda3/bin/python -IsB scan.py "$src/ssp" >summary.json
(cd "$src";sha256sum --strict --status -c "$root/peak_qmpi_1791797.txt")
sha256sum *.py *.txt *.json grid.csv job.sbatch >artifacts.sha256
echo EARLY_WIND_MASS_MEASURED >COMPLETE
