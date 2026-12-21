#!/bin/bash
#SBATCH --job-name=rar-z9-peaks
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_peaks_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_peaks_%j.err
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
cmp "$0" <(show tools/peak_z9_peaks.sbatch)
out=$base/analysis/peak_z9_peaks_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Exploratory density peaks and physical contraction. Mode $mode. No simulation, snapshots or backups. 1 GiB allowance." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_z9_peaks peak_z9_flow lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show tools/$name.py >"$name.py"
done
show results/peak_reference_zoom_1781057/pilot.tsv >pilot.tsv
show results/peak_z9_flow_1797659/summary.json >prior.json
case "$mode" in
q|fine)
    roots=(q)
    ln -s "$base/runs/peak_z9_wide_parent9_82MvtRxJ" q
    (cd q;grep -Fxq 'PARENT_Z9_VERIFIED q' COMPLETE
     grep -Fxq 1795165 jobid.txt
     grep -Fxq 26dbffe2848686cdc0557f095e95118d4e11593f revision.txt
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
    if [[ $mode == fine ]];then
        roots=(q fine)
        [[ ${3:-} =~ ^[0-9]+$ ]]
        ln -s "/gpfs/kjhan/RAR_QUMOND/runs/peak_z9_wide_parent9_half_crUBsdBa" fine
        (cd fine
         grep -Fxq "$3" jobid.txt
         grep -Fxq d43fb470c5f1e86c12a7c6ba7ea6266b9bed6aac revision.txt
         grep -Fxq Z9_HALF_PARENT_VERIFIED COMPLETE
         cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_z9_wide.sbatch")
         sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
        sed 's/^ nstepmax=1500$/ nstepmax=3000/' q/effective.nml |cmp - fine/effective.nml
        test q/ic8 -ef fine/ic8
        cmp q/ramses_final3d fine/ramses_final3d
        cmp q/selection.json fine/selection.json
    fi
    ;;
pair)
    roots=(q l)
    show tools/peak_z9_pair.sh >pair.sh
    bash pair.sh "$repo" "$base"
    ;;
*) exit 2 ;;
esac
readlink -f "${roots[@]}" >parents.txt
sha256sum job.sbatch revision.txt policy.txt parents.txt *.py pilot.tsv prior.json >inputs.sha256
for b in "${roots[@]}";do
    sha256sum "$b"/{inputs.sha256,artifacts.sha256,summary.json} "$b"/output_00001/{info_00001.txt,data_00001.h5} >>inputs.sha256
done
/home/kjhan/miniconda3/bin/python -sB peak_z9_peaks.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 parents.txt summary.json catalogue.npz >artifacts.sha256
echo "Z9_PEAKS_VERIFIED $mode" >COMPLETE
