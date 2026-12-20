#!/bin/bash
#SBATCH --job-name=rar-p2-sphere
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_sphere_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_sphere_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_p2_sphere.sbatch)
out=$base/rar_p2_sphere_${SLURM_JOB_ID:?}
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 1073741824
echo "Imaging-based force tables only. No test velocities, snapshots or backups. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/rar_p2_sphere.py >sphere.py
get(){
    local d=results/rar_p2_$1 name=$2 dest=$3
    show "$d/$name.csv" >"$dest.csv"
    hash=$(show "$d/artifacts.sha256" |awk -v f="$name.csv" '$2==f{print $1}')
    [[ $hash =~ ^[0-9a-f]{64}$ ]]
    echo "$hash  $dest.csv" >>inputs.sha256
}
get ring_inventory_1778409 rings rings
get wallaby_force_1769157 accelerations DR1
get j100426_1778614 accelerations DR1extra
get dr2h_predict_1773349 accelerations DR2H
get s4g_force_1790220 fields S4G
sha256sum --strict --status -c inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB sphere.py >report.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt sphere.py inputs.sha256 models.csv signed.csv limits.csv shells.csv summary.csv report.txt >artifacts.sha256
echo WALLABY_SPHERICAL_PROFILES_BLIND >COMPLETE
