#!/bin/bash
#SBATCH --job-name=rar-fire-zones
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_zones_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_zones_%j.err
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
cmp "$0" <(show tools/rar_fire_harm.sbatch)
out=$base/rar_fire_zones_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Static FIRE controls and gas. Fixed geometry and tracer. No observed targets, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_harm.py >task.py
check(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    grep -Fxq "$2" "$src/COMPLETE"
}
check rar_fire_sides_1797526 FIRE_SIDES_VERIFIED
src=$base/rar_fire_sides_1797526
cp "$src"/{native,reference,stencil}.py .
ln -s "$src"/{m11b,m11c,m11v}.npz .
check rar_p2_fireqfield_1797205 FIRE_Q_COMPARISON_VERIFIED
ln -s "$base/rar_p2_fireqfield_1797205/m11q_native.npz" m11q.npz
show results/rar_fire_motion_1797467/rings.csv >rings.csv
for x in m11b:rar_p2_fireqfield_1797200 m11q:rar_p2_fireqfield_1797205 m11c:rar_fire_mhdfield_1797369_1 m11v:rar_fire_mhdfield_1797369_2;do
    for t in fields scores;do
        show "results/${x#*:}/$t.csv" >"${x%:*}_$t.csv"
        cmp "${x%:*}_$t.csv" "$base/${x#*:}/$t.csv"
    done
done
sha256sum *.py *.csv *.npz revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_HARMONICS_VERIFIED progress.txt
for t in angles controls speeds summary;do
    cmp "$t.csv" "$base/rar_fire_harm_1797638/$t.csv"
done
cmp "$base/rar_fire_harm_1797638/artifacts.sha256" <(show results/rar_fire_harm_1797638/artifacts.sha256)
(cd "$base/rar_fire_harm_1797638";sha256sum --strict --status -c artifacts.sha256)
sha256sum spatial.csv regions.csv task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt angles.csv controls.csv speeds.csv summary.csv >artifacts.sha256
echo FIRE_ZONES_VERIFIED >COMPLETE
