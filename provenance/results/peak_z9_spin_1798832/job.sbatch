#!/bin/bash
#SBATCH --job-name=rar-z9-spin
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_spin_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_spin_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_z9_spin.sbatch)
out=$base/analysis/peak_z9_spin_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Gas angular momentum and radial kinetic energy. Mode $mode. No simulation, snapshots or backups. 1 GiB allowance." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_z9_spin peak_z9_peaks peak_z9_flow lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show tools/$name.py >"$name.py"
done
case "$mode" in
    q) id=1797720;label=q ;;
    l) id=1798823;label=pair ;;
    fine) id=1797726;label=fine ;;
    *) exit 2 ;;
esac
src=$base/analysis/peak_z9_peaks_$id
(cd "$src"
 grep -Fxq "Z9_PEAKS_VERIFIED $label" COMPLETE
 source_rev=79b34f88bd7db9f19bf063af48f6ddb8ac81a698
 if [[ $id == 1798823 ]];then source_rev=be5b5fd6ce7f63e382ef53b9decae81c407cc986;fi
 grep -Fxq "$source_rev" revision.txt
 cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_z9_peaks.sbatch")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
for f in peak_z9_peaks peak_z9_flow ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    cmp "$f.py" "$src/$f.py"
done
show results/peak_z9_peaks_1797720/catalogue.npz >reference.npz
show results/peak_reference_zoom_1781057/pilot.tsv >pilot.tsv
cmp pilot.tsv "$src/pilot.tsv"
cp "$src/catalogue.npz" .
cp "$src/artifacts.sha256" parent.sha256
ln -s "$(realpath "$src/$mode")" "$mode"
echo "$id $mode $(realpath "$mode")" >parent.txt
sha256sum job.sbatch revision.txt policy.txt *.py *.npz pilot.tsv parent.* "$mode"/summary.json "$mode"/output_00001/{info_00001.txt,data_00001.h5} >inputs.sha256
/home/kjhan/miniconda3/bin/python -sB peak_z9_spin.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 parent.* summary.json >artifacts.sha256
echo "Z9_SPIN_VERIFIED $mode" >COMPLETE
