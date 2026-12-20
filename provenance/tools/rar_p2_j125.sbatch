#!/bin/bash
#SBATCH --job-name=rar-p2-j125
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_j125_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_p2_j125_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND/analysis
rev=$1
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/rar_p2_j125.sbatch)
out=$base/rar_p2_j125_${SLURM_JOB_ID:?}
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail . |tail -1)" -gt 1073741824
echo "Imaging-based force tables only. No test velocities, snapshots or backups. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
show tools/rar_p2_j125.py >j125.py
get(){
    local d=results/rar_p2_$1 name=$2 dest=$3
    show "$d/$name.csv" >"$dest.csv"
    hash=$(show "$d/artifacts.sha256" |awk -v f="$name.csv" '$2==f{print $1}')
    [[ $hash =~ ^[0-9a-f]{64}$ ]]
    echo "$hash  $dest.csv" >>inputs.sha256
}
get dr2h_select_1773332 candidates targets
get dr2h_sps_1773341 stellar_mass_profiles stars
get dr2h_hi_1773203 hi_profiles gas
get dr2h_hi_1773203 hi_fits fits
get dr2h_predict_1773349 accelerations reference
show tools/rar_p2_sphere.py >sphere.py
show results/rar_p2_dr2h_predict_1773349/inputs.sha256 >frozen.sha256
for f in ngc2403_fr02_periodic_boxes rar_paper2_wallaby_force; do
    git -C "$repo" show "337ce7690464f771ce0c7df971b63785de19bc7e:provenance/tools/$f.py" >"$f.py"
    awk -v f="$f.py" '$2=="provenance/tools/"f {print $1"  "f}' frozen.sha256 >>inputs.sha256
done
test "$(wc -l <inputs.sha256)" = 7
sha256sum --strict --status -c inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB j125.py >progress.txt
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt j125.py sphere.py inputs.sha256 predicted.csv sensitivity.csv summary.csv progress.txt >artifacts.sha256
echo J125956_SIGNED_FIELD_AND_HALO_SENSITIVITY >COMPLETE
