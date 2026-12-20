#!/bin/bash
#SBATCH --job-name=rar-fire-mhdfield
#SBATCH --partition=normal
#SBATCH --array=1-3%2
#SBATCH --dependency=aftercorr:1797358
#SBATCH --kill-on-invalid-dep=yes
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=00:25:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mhdfield_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_mhdfield_%A_%a.err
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
cmp "$0" <(show tools/rar_fire_mhdfield.sbatch)
out=$base/rar_fire_mhdfield_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 z=0 post-processing. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_mhdfield.py >task.py
hosts=(m11a m11c m11v m11b)
host=${hosts[$SLURM_ARRAY_TASK_ID]}
src=$base/rar_fire_mhdgas_1797358_$SLURM_ARRAY_TASK_ID
grep -Fxq FIRE_MHD_GAS_VERIFIED "$src/COMPLETE"
test "$(<"$src/revision.txt")" = dff143bd7a719d81df92d2103ba1b6e06c0e0a94
test "$(<"$src/host.txt")" = "$host"
cmp "$src/job.sbatch" <(show tools/rar_fire_mhdgas.sbatch)
cmp "$src/task.py" <(show tools/rar_fire_mhdgas.py)
cmp "$src/pin.json" <(show results/rar_fire_mhdpins_1797355/$host.json)
cmp "$src/plan.md" <(show fire_mhd_plan_2026-12-21.md)
(cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$src/plan.md" .
cp "$src/artifacts.sha256" extraction.sha256
echo "mhd_$host" >host.txt
ln -s "$src/native.npz" "mhd_${host}_native.npz"
ref=$base/rar_fire_fieldcheck_1797011
cmp "$ref/artifacts.sha256" <(show results/rar_fire_fieldcheck_1797011/artifacts.sha256)
(cd "$ref";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
cp "$ref"/{native.py,reference.py,stencil.py} .
show tools/rar_fire_nativeview.py >projection.py
show tools/rar_fire_regularity.py | sed '/^catalog, rings =/,$d' >regular.py
# Use the archived Core comparison unchanged except for host IDs and caching model speeds.
show results/rar_p2_fireqfield_1797200/task.py | sed \
    -e 's/^assert host in ("m11b", "m11q")$/assert host in ("mhd_m11a", "mhd_m11c", "mhd_m11v", "mhd_m11b")/' \
    -e '/^scores, diffs =/a models = {}' \
    -e '/^    for beam, pred in model(angle).items():/a\        models[angle, beam] = pred.copy()' >baseline.py
grep -Fq 'models[angle, beam]' baseline.py
sha256sum *.py plan.md extraction.sha256 host.txt *.npz revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_MHD_FIELD_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt baseline.py host.txt extraction.sha256 fields.csv checks.csv choices.csv velocity.csv scores.csv differences.csv summary.json fixed.csv vectors.csv support.csv >artifacts.sha256
echo FIRE_MHD_FIELD_VERIFIED >COMPLETE
