#!/bin/bash
#SBATCH --job-name=rar-wind-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_wind_cooling_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_wind_cooling_check_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
src=$base/runs/peak_wind_cooling_1791850
orig=$base/runs/peak_qmpi_1791797
root=$base/analysis/peak_wind_cooling_check_$SLURM_JOB_ID
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_wind_cooling_check.sbatch")
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
(cd "$src"
 grep -Fxq a2e08598d3b2228eec69948a793033baa7b5c081 revision.txt
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_wind_cooling.sbatch")
 cmp grid.csv <(git -C "$repo" show "$rev:provenance/results/peak_wind_inventory_1791805/grid.csv")
 sha256sum --strict --status -c inputs.sha256 staged.sha256
 cmp run/effective.nml effective.nml
 grep -Fq 'Run completed' run/rank_0.log
 shopt -s nullglob
 dumps=(run/output_* run/backup_*)
 test "${#dumps[@]}" = 0)
(cd "$orig"
 cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/peak_qmpi_1791797/artifacts.sha256")
 sha256sum --strict --status -c artifacts.sha256 logs.sha256)
for k in 0 1 2 3;do
    pat='RAR_RETURN_(SSP|ROW)_V1|RAR_GLOBAL_INVENTORY_V1'
    cmp <(grep -E "$pat" "$src/run/rank_$k.log" || true) <(grep -E "$pat" "$orig/continuous/rank_$k.log" || true)
done
ln -s "$src/run" .
cp "$src"/{targets.txt,effective.nml,commands.txt,policy.txt,probe.f90,AUDITED,grid.csv} .
cp "$src/job.sbatch" evolution.sbatch
cp "$src/inputs.sha256" evolution.sha256
cp "$src/revision.txt" parent.txt
sha256sum "$src"/{inputs.sha256,targets.txt,run/rank_*.log} "$orig/logs.sha256" >inputs.sha256
git -C "$repo" show "$rev:provenance/tools/peak_wind_cooling.py" >replay.py
/home/kjhan/miniconda3/bin/python -IsB replay.py check >summary.json
sha256sum --strict --status -c inputs.sha256
if [[ -e "$src/COMPLETE" ]];then
    (cd "$src";sha256sum --strict --status -c artifacts.sha256 logs.sha256)
    for filename in cool.csv mixtures.csv summary.json;do cmp "$filename" "$src/$filename";done
fi
sha256sum *.sbatch *.txt *.nml *.f90 AUDITED inputs.sha256 evolution.sha256 replay.py *.csv summary.json >artifacts.sha256
echo WIND_RESPONSE_MEASURED >COMPLETE
