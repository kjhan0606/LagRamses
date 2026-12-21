#!/bin/bash
#SBATCH --job-name=rar-r2-slice
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_slice_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_r2_slice_%j.err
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
cmp "$0" <(show tools/peak_r2_slice.sbatch)
out=$base/analysis/peak_r2_slice_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Initial baryon slice, two draws, no evolution, snapshots or backups. 512 MiB allowance.' >policy.txt
export MPLCONFIGDIR="$out/mpl"
show tools/peak_r2_slice.py >task.py
show tools/lcdm_g434_trace_density.py >lcdm_g434_trace_density.py
show peak_r2_draw_plan_2026-12-21.md >plan.md
ln -s "$base/initial_conditions/peak_r2_draw_1799725" draw
(cd draw;test ! -e FAILED
 grep -Fxq PAIRED_R2_DRAW_MEASURED COMPLETE
 grep -Fxq a1f0fd1aeac3c30d6d6f73e322d248c6827b70ec revision.txt
 sha256sum --strict --status -c artifacts.sha256 products.sha256 inputs.sha256)
cmp draw/prior/artifacts.sha256 <(show results/peak_r2_zoom_1799475/artifacts.sha256)
cmp draw/fields/artifacts.sha256 <(show results/peak_r2_fields_1799585/artifacts.sha256)
(cd draw/fields;sha256sum --strict --status -c artifacts.sha256 fields.sha256)
(cd draw/prior;sha256sum --strict --status -c artifacts.sha256 products.sha256)
sha256sum job.sbatch revision.txt policy.txt plan.md *.py draw/{artifacts,products,inputs}.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt plan.md inputs.sha256 summary.json gas_draw.pdf gas_draw.png >artifacts.sha256
echo R2_MAP_MEASURED >COMPLETE
