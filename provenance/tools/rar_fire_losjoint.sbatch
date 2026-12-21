#!/bin/bash
#SBATCH --job-name=rar-losjoint
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_losjoint_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_fire_losjoint_%j.err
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
cmp "$0" <(show tools/rar_fire_losjoint.sbatch)
out=$base/rar_fire_losjoint_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 2147483648
cp "$0" job.sbatch
echo "$rev" >revision.txt
echo 'Archived static forces only. No observed speeds or snapshots. Disk budget 64 MiB.' >policy.txt
show tools/rar_fire_losjoint.py >task.py
show tools/rar_fire_losscore.py |sed '/^fits,views = /,$d' >previous.py
show results/rar_fire_losscore_1799710/fits.csv >oldfits.csv
show results/rar_fire_losscore_1799710/views.csv >oldviews.csv
for j in {0..7};do
    d=$base/rar_fire_losfields_1799689_$j
    grep -Fxq LOS_FIELDS_VERIFIED "$d/COMPLETE"
    grep -Fxq 90989314a0a234a7331b8751c543dcc300787b3c "$d/revision.txt"
    cmp "$d/job.sbatch" <(show tools/rar_fire_losfields.sbatch)
    cmp "$d/task.py" <(show tools/rar_fire_losfields.py)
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
sha256sum *.py *.npz job.sbatch *.csv *.txt "$base"/rar_fire_losfields_1799689_?/artifacts.sha256 >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >progress.txt
sha256sum --strict --status -c inputs.sha256
grep -Fxq LOS_JOINT_VERIFIED progress.txt
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 progress.txt trials.csv best.csv report.csv joint.pdf joint.png >artifacts.sha256
echo LOS_JOINT_VERIFIED >COMPLETE
