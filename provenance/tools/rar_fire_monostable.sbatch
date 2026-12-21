#!/bin/bash
#SBATCH --job-name=rar-monostable
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_monostable_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_monostable_%j.err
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
cmp "$0" <(show tools/rar_fire_monostable.sbatch)
out=$base/rar_fire_monostable_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Archived static forces only. No observed speeds or snapshots. Disk budget 64 MiB.' >policy.txt
show tools/rar_fire_monostable.py >task.py
show tools/rar_fire_losscore.py |sed '/^fits,views = /,$d' >previous.py
show tools/rar_fire_monocommon.py >common.py
show tools/rar_p2_firehalo.py |sed '/^data, points, radii =/,$d' >shape.py
for j in {0..7};do
    run=1799795
    pin=bb724b4b40cb8a255b28a7ff4ae820c3f1c44b13
    if [[ $j == 6 ]];then run=1799814;pin=ff7ec30a46951f416e218e13aa3d659867b488d9;fi
    u=$base/rar_fire_monofield_${run}_$j
    grep -Fxq SPHERICAL_FIELDS_VERIFIED "$u/COMPLETE"
    grep -Fxq "$pin" "$u/revision.txt"
    cmp "$u/task.py" <(git -C "$repo" show "$pin:provenance/tools/rar_fire_monofield.py")
    (cd "$u";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$u/artifacts.sha256" "source$j.sha256"
    cp "$u/shells.csv" "shells$j.csv"
    d=$base/rar_fire_splitlos_1799756_$j
    grep -Fxq LOS_FIELDS_VERIFIED "$d/COMPLETE"
    grep -Fxq 6483c31d38d36659c3feff17133232752d8d62d8 "$d/revision.txt"
    cmp "$d/job.sbatch" <(show tools/rar_fire_splitlos.sbatch)
    cmp "$d/original.py" <(show tools/rar_fire_losfields.py)
    cmp "$d/split.py" <(show tools/rar_fire_splitlos.py)
    cp "$d/resolved.csv" "resolved$j.csv"
    (cd "$d";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$d/tensors.csv" "tensors$j.csv"
    show results/rar_fire_radtransfer_1799386_$j/profiles.csv >"profiles$j.csv"
done
d=$base/rar_fire_donorgas_1797763
cmp "$d/inputs.sha256" <(show results/rar_fire_donorgas_1797763/inputs.sha256)
(cd "$d";sha256sum --strict --status -c inputs.sha256)
ln -s "$d"/{m11b,m11c,m11h}.npz .
cp "$d"/{native,stencil,reference}.py .
show results/rar_fire_donorgas_1797763/rotation.csv >rotation.csv
export MPLCONFIGDIR="$out/.mpl" MPLBACKEND=Agg
sha256sum *.py *.npz job.sbatch *.csv *.txt source?.sha256 "$base"/rar_fire_splitlos_1799756_?/artifacts.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq COMMON_PROFILE_VERIFIED progress.txt
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 progress.txt stable.csv profiles.csv stable.png stable.pdf accuracy.csv >artifacts.sha256
echo COMMON_PROFILE_VERIFIED >COMPLETE
