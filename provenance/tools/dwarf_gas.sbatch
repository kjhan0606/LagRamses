#!/bin/bash
#SBATCH --job-name=rar-dwarf-gas
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_gas_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/dwarf_gas_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
n=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
case "$n" in
    256) id=1779022; tid=1756982 ;;
    512) id=${3:-1779023}; tid=${4:-1774172} ;;
    *) exit 1 ;;
esac
[[ $id =~ ^[0-9]+$ && $tid =~ ^[0-9]+$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/dwarf_gas.sbatch)
root=$base/analysis/dwarf_gas_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
free=$(df -B1 --output=avail .|tail -1)
test "$free" -gt 1073741824
echo "Read $n parent traces, evaluate linear z99 fields in memory. No evolution or snapshot. Allow 1 GiB. free_bytes=$free" > policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in dwarf_gas g973_ranks qumond_parent_spectra lcdm_g434_trace_density lcdm_g434_music_replay;do
    show "tools/$name.py" > "$name.py"
done
screen=$base/analysis/dwarf_zoom_screen_$id
src=$base/analysis/dwarf_trace_all_$tid
test "$(realpath "$screen/trace")" = "$src/products"
grep -Fxq "DWARF_SCREEN_VERIFIED $n" "$screen/COMPLETE"
grep -Fxq "DWARF_TRACE_${n}_VERIFIED" "$src/COMPLETE"
if [[ $n == 256 ]];then
    for folder in "$screen" "$src";do
        cmp "$folder/artifacts.sha256" <(show "results/${folder##*/}/artifacts.sha256")
    done
fi
(cd "$screen";sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$src";sha256sum --strict --status -c artifacts.sha256)
cp "$screen/screen.csv" .
ln -s "$src/products" trace
ln -s "$base/initial_conditions/dmo_parent_z49_n512_1754998" parent
ln -s "$base/initial_conditions/peak_reference_ic_1781020" ref
show results/g973_ic_1757119/points.txt >points.txt
show results/g973_ranks_1794547/ranks.json >ranks.json
show results/g973_weight_1794637/weight.json >weight.json
show results/dwarf_parent_ic_1754998/artifacts.sha256 |grep -F '  work/wnoise_0009.bin' >noise.sha256
show results/peak_reference_ic_1781020/inputs.sha256 |grep -E '  (normalization.json|[ql]/transfer_z99.dat)$' >transfers.sha256
test "$(wc -l < transfers.sha256)" = 3
(cd parent;sha256sum --strict --status -c "$root/noise.sha256")
(cd ref;sha256sum --strict --status -c "$root/transfers.sha256")
sha256sum job.sbatch *.py revision.txt policy.txt points.txt ranks.json weight.json noise.sha256 transfers.sha256 screen.csv "$screen/artifacts.sha256" "$src"/{artifacts.sha256,products/traces.npz} >inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -IsB dwarf_gas.py "$n"
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch dwarf_gas.py policy.txt inputs.sha256 noise.sha256 transfers.sha256 screen.csv summary.json measurements.csv >artifacts.sha256
echo "DWARF_GAS_$n" >COMPLETE
