#!/bin/bash
#SBATCH --job-name=rar-g434-meshctrl
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_meshctrl_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_meshctrl_%j.err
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
cmp "$0" <(show tools/g434_meshctrl.sbatch)
out=$base/analysis/g434_meshctrl_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 6442450944
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read Group 434 saved gas states only. No evolution or snapshots. Allow 6 GiB for temporary tables.' >policy.txt
show results/g434_verified_epoch_1791873/checkpoint.sha256 >early.sha256
show results/g434_q276_1793793/g434_verified_epoch.py >epoch.py
show results/g434_verified_epoch_1791873/thermal.json >early.json
show results/g434_q276_1793793/summary.json >late.json
show results/g434_expand_1795351/gradients.csv >reference.csv
show tools/g434_risk.py >measure.py
show tools/lcdm_g205_spatial_refinement_z49.py >grid.py
show results/g434_history_1792991/inputs.sha256 | grep 'qumond_g434_sources_1774968/checkpoint.sha256$' >control.sha256
test "$(wc -l <control.sha256)" = 1
sha256sum --strict --status -c control.sha256
control=$base/runs/qumond_g434_sources_1774968
grep -Fxq G434_NEWTON_GRAVITY_CONTROL_VERIFIED "$control/COMPLETE"
cp "$control/checkpoint.sha256" newton.sha256
show tools/g434_meshpair.py >compare.py
sha256sum job.sbatch revision.txt policy.txt *.py *.json *.csv early.sha256 control.sha256 newton.sha256 >inputs.sha256
scratch=$(mktemp -d /tmp/g434_meshpair_XXXXXXXX)
test "$(df -B1 --output=avail "$scratch"|tail -1)" -gt 6442450944
py=/home/kjhan/miniconda3/bin/python
early=$base/runs/qumond_g434_sources_1765639
( cd "$early";sha256sum --strict --status -c "$out/early.sha256"
  cd "$out"; "$py" -IsB measure.py 195 "$early/output_00005/data_00005.h5" --paired "$scratch" ) &
pid=$!
(cd "$control";sha256sum --strict --status -c checkpoint.sha256)
"$py" -IsB measure.py 195 "$control/output_00003/data_00003.h5" --newton "$scratch"
wait "$pid"
"$py" -IsB compare.py "$scratch" --newton
for file in census_195.csv peaks_195.csv site_195.json; do
    cmp "$file" <(show "results/g434_risk_1795849/$file")
done
sha256sum --strict --status -c inputs.sha256
sha256sum *.py *.csv *.json job.sbatch *.txt early.sha256 control.sha256 newton.sha256 inputs.sha256 >artifacts.sha256
echo G434_GRAVITY_CONTROL_EXPANSION_COMPARISON >COMPLETE
