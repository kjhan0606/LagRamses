#!/bin/bash
#SBATCH --job-name=rar-dw-pressure
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_pressure_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_pressure_%j.err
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
cmp "$0" <(show tools/dwarf_pressure.sbatch)
out=$base/analysis/dwarf_pressure_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 536870912
cp "$0" job.sbatch
echo "$rev" >revision.txt
show dwarf_pressure_plan_2026-12-21.md >plan.md
echo 'Variable gas pressure on mock discs and shape comparison. No measured velocity field, snapshots or backups. 512 MiB allowance.' >policy.txt
show tools/dwarf_beam.py >dwarf_beam.py
show tools/dwarf_pressure.py >task.py
get(){
    local key=$1 file=$2 path=$3
    if [[ "$file" != products/planes.npz ]];then
        show "results/$key/$file" >"$path"
    else
        ln -s "$base/analysis/${key/\//_}/$file" "$path"
    fi
    show "results/$key/artifacts.sha256" |awk -v f="$file" -v p="$path" '$2==f{print $1"  "p}'|sha256sum --strict --status -c -
}
get dwarf_beam47_1799112 maps.npz maps.npz
get dwarf_beam47_1799112 curves.csv curves.csv
get dwarf_beam_dm_1799107 dense.csv dense.csv
get dwarf_mass_shape_1799091 predictions.csv predictions.csv
get dwarf_mass_shape_1799091 checks.csv checks.csv
get ddo133_baryons_1674140 ddo133_maps.json beams.json
for k in p3_0 p3_20 iorio_0 iorio_20;do
    get ddo133_maps_1753106 "products/$k.npz" "$k.npz"
done
for i in {0..11};do
    get ddo133_mass_1753409/"$i" products/planes.npz "planes$i.npz"
done
sha256sum job.sbatch plan.md revision.txt policy.txt task.py dwarf_beam.py *.csv *.npz beams.json >inputs.sha256
py=/home/kjhan/miniconda3/bin/python
"$py" -IsB dwarf_beam.py >replay.json
for f in contrasts.csv response.csv;do
    show results/dwarf_beam_1799145/artifacts.sha256 |awk -v f="$f" '$2==f'|sha256sum --strict --status -c -
done
sha256sum contrasts.csv response.csv replay.json >>inputs.sha256
"$py" -IsB task.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 policy.txt plan.md summary.json ranges.csv closest.csv witnesses.csv trials.npz >artifacts.sha256
echo DWARF_PRESSURE_VERIFIED >COMPLETE
