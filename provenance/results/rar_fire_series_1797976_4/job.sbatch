#!/bin/bash
#SBATCH --job-name=rar-fire-series
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:45:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_series_%A_%a.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_series_%A_%a.err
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
cmp "$0" <(show tools/rar_fire_series.sbatch)
out=$base/rar_fire_series_${SLURM_ARRAY_JOB_ID}_$SLURM_ARRAY_TASK_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Read pinned public gas energies and momenta from snapshots 598 to 600. No observed rotation, new simulation, snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_series.py >task.py
use(){
    local src=$base/$1
    for h in inputs artifacts;do cmp "$src/$h.sha256" <(show results/$1/$h.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
}
case "$SLURM_ARRAY_TASK_ID" in
    1) name=m11q;run=m11q_res880;d=rar_p2_fireqgas_1797183 ;;
    2) name=m11b;run=m11b_res2100;d=rar_fire_expand_1797057 ;;
    3) name=m11i;run=m11i_res7100;d=rar_fire_native_1796999 ;;
    4) name=m11e;run=m11e_res7100;d=rar_fire_native_1796999 ;;
    5) name=m11d;run=m11d_res7100;d=rar_fire_expand_1797056 ;;
    *) exit 1 ;;
esac
use "$d"
use rar_fire_donorgas_1797763
show fire_core_momentum_plan_2026-12-21.md >plan.md
show results/rar_fire_native_1796999/remote.py >remote.py
cp "$base/rar_fire_donorgas_1797763"/{native,reference,stencil}.py .
if [[ "$name" == m11q ]];then
    cp "$base/$d/host.json" .
    cp "$base/$d/aperture.json" summary.json
    cp "$base/$d/ledger.tsv" old.tsv
else
    cp "$base/$d/${name}_host.json" host.json
    cp "$base/$d/${name}_summary.json" summary.json
    cp "$base/$d/${name}_ranges.tsv" old.tsv
fi
ln -s "$base/$d/${name}_native.npz" cells.npz
cmp cells.npz "$base/rar_fire_donorgas_1797763/$name.npz"
curl -fsSL --retry 2 --max-time 45 "https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core/$run/snapshot_times.txt" >times.txt
hash=106bd15856d04e27e63db04db93329f46df5c28c3a12c82c3a7be68be92df280
if [[ "$name" == m11q || "$name" == m11b ]];then hash=b2232f6b1c125b3546aaf4f3c53ec75b16644e2d591c53b26d3fb15d47a7e1b9;fi
echo "$hash  times.txt"|sha256sum --strict --status -c -
echo "$name" >label.txt
sha256sum *.py *.npz *.json *.txt job.sbatch old.tsv plan.md >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py "$name" >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_SERIES_VERIFIED progress.txt
sha256sum energy.npy >energy.sha256
sha256sum task.py job.sbatch revision.txt policy.txt label.txt inputs.sha256 progress.txt ranges.tsv moments.csv energy.sha256 >artifacts.sha256
echo FIRE_SERIES_VERIFIED >COMPLETE
