#!/bin/bash
#SBATCH --job-name=rar-fire-motion
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_motion_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_motion_%j.err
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
cmp "$0" <(show tools/rar_fire_motion.sbatch)
out=$base/rar_fire_motion_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'FIRE-2 z=0 post-processing. No observed target velocities, new snapshots or backups. 1 GiB budget.' >policy.txt
show tools/rar_fire_motion.py >task.py
for link in m11c:1 m11v:2;do
    host=${link%:*}
    label=rar_fire_mhdfield_1797369_${link#*:}
    src=$base/$label
    for key in inputs artifacts;do cmp "$src/$key.sha256" <(show results/$label/$key.sha256);done
    (cd "$src";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    grep -Fxq FIRE_MHD_FIELD_VERIFIED "$src/COMPLETE"
    ln -s "$src/mhd_${host}_native.npz" "$host.npz"
    for f in velocity fields vectors;do cp "$src/$f.csv" "${host}_$f.csv";done
    if [[ $host == m11c ]];then
        cp "$src"/{native,reference,stencil,regular,projection}.py .
    else
        for f in native reference stencil regular projection;do cmp "$src/$f.py" "$f.py";done
    fi
done
sha256sum *.py *.npz *.csv revision.txt job.sbatch policy.txt >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq FIRE_MOTION_VERIFIED progress.txt
sha256sum task.py job.sbatch revision.txt policy.txt inputs.sha256 progress.txt rings.csv slopes.csv subsets.csv zones.csv >artifacts.sha256
echo FIRE_MOTION_VERIFIED >COMPLETE
