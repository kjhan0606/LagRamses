#!/bin/bash
#SBATCH --job-name=rar-r2-bands
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_bands_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_bands_%j.err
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
cmp "$0" <(show tools/peak_r2_bands.sbatch)
out=$base/analysis/peak_r2_bands_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_r2_bands_plan_2026-12-21.md >plan.md
echo 'Fixed Eulerian L11 volumes, GRAFIC fields only. No new dumps or backups. 512 MiB diagnostics.' >policy.txt
show tools/peak_r2_bands.py >task.py
for f in peak_r2_gas lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density ramses_snapshot_units;do
    show "tools/$f.py" > "$f.py"
done
ln -s "$base/initial_conditions/peak_r2_fields_1799585" fields
cmp fields/artifacts.sha256 <(show results/peak_r2_fields_1799585/artifacts.sha256)
(cd fields; test ! -e FAILED; sha256sum --strict --status -c artifacts.sha256 fields.sha256)
ln -s fields/q q
ln -s fields/l l
sha256sum job.sbatch revision.txt policy.txt plan.md *.py fields/{artifacts,fields}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt plan.md inputs.sha256 summary.json >artifacts.sha256
echo R2_BANDS_MEASURED >COMPLETE
