#!/bin/bash
#SBATCH --job-name=rar-z9-refine
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --time=00:30:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_direction_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_direction_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=/home/kjhan/BackUP/rar
repo=$root/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_direction.sbatch)
out=$base/analysis/peak_z9_direction_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show peak_z9_direction_plan_2026-12-21.md >plan.md
echo 'Static gravity at z near 9. Read one verified parent, no simulation, snapshots or backups. 512 MiB disk allowance.' >policy.txt
show tools/peak_z9_direction.py >task.py
d=peak_z9_gravity_1797836
src=$base/analysis/$d
show results/$d/inputs.sha256 >original.sha256
show results/$d/artifacts.sha256 >previous.sha256
cmp original.sha256 "$src/inputs.sha256"
cmp previous.sha256 "$src/artifacts.sha256"
ln -s "$base/runs/peak_z9_wide_parent9_82MvtRxJ" q
test q -ef "$src/q"
(cd q
 grep -Fxq 1795165 jobid.txt
 grep -Fxq "PARENT_Z9_VERIFIED q" COMPLETE
 test ! -e FAILED)
cp "$src/summary.json" prior.json
awk '$2=="summary.json"{print $1"  prior.json"}' previous.sha256|sha256sum --strict --status -c -
for f in peak_l13_matter lcdm_g434_trace_density lcdm_g434_music_replay peak_uniform_force peak_z9_gravity peak_z9_peaks peak_z9_flow lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    cp "$src/$f.py" .
done
awk '$2~/\.py$/ || $2~/^q\//' original.sha256 >legacy.sha256
sha256sum --strict --status -c legacy.sha256
sha256sum job.sbatch revision.txt plan.md policy.txt *.py prior.json original.sha256 previous.sha256 legacy.sha256 >inputs.sha256
cat legacy.sha256 >>inputs.sha256
/home/kjhan/miniconda3/bin/python -sB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt plan.md policy.txt inputs.sha256 summary.json measurements.csv progress.txt >artifacts.sha256
echo Z9_DIRECTION_VERIFIED >COMPLETE
