#!/bin/bash
#SBATCH --job-name=rar-dw-radial
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_radial_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_radial_%j.err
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
cmp "$0" <(show tools/dwarf_radial.sbatch)
out=$base/analysis/dwarf_radial_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show dwarf_radial_plan_2026-12-21.md >plan.md
echo 'Static radial profiles and shape bounds only. No measured velocities, snapshots or backups. 512 MiB allowance.' >policy.txt
show tools/dwarf_radial.py >task.py
show results/dwarf_forces_1799070/forces.csv >forces.csv
show results/dwarf_forces_1799070/artifacts.sha256 |awk '$2=="forces.csv"'|sha256sum --strict --status -c -
get(){
    local key=$1 file=$2 path=$3
    if [[ "$file" != planes.npz ]];then
        show "results/$key/products/$file" >"$path"
    else
        ln -s "$base/analysis/${key/\//_}/products/$file" "$path"
    fi
    show "results/$key/artifacts.sha256" |awk -v f="products/$file" -v p="$path" '$2==f{print $1"  "p}'|sha256sum --strict --status -c -
}
for i in {0..5};do
    get ddo47_outer_1756508/"$i" rings.csv "ring$i.csv"
    get ddo47_outer_1756508/"$i" summary.csv "mass$i.csv"
done
for i in {0..11};do
    get ddo133_mass_1753409/"$i" checks.csv "checks$i.csv"
    get ddo133_mass_1753409/"$i" planes.npz "planes$i.npz"
done
sha256sum job.sbatch plan.md revision.txt policy.txt task.py *.csv *.npz >inputs.sha256
/home/kjhan/miniconda3/bin/python -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt plan.md summary.json trials.csv profiles.csv >artifacts.sha256
echo DWARF_RADIAL_VERIFIED >COMPLETE
