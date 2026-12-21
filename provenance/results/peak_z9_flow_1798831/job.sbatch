#!/bin/bash
#SBATCH --job-name=rar-gas-expansion
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_flow_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_flow_%j.err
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
cmp "$0" <(show tools/peak_z9_flow.sbatch)
out=$base/analysis/peak_z9_flow_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Gas expansion at fixed comoving sites. Mode $mode. No simulation, snapshots or backups. 1 GiB allowance." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_z9_flow lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show tools/$name.py >"$name.py"
done
show results/peak_reference_zoom_1781057/pilot.tsv >pilot.tsv
show results/peak_zoom_sites_1774962/catalog.tsv >catalog.tsv
roots=(q l)
case $mode in
early)
    ln -s "$base/runs/peak_reference_epoch_1781089" q
    ln -s "$base/runs/peak_reference_epoch_1781202" l
    echo '92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  q/artifacts.sha256
2ee6886db7fcd2fadbd44026eaf1b91355b050305f22bae93e43f9182e166671  l/artifacts.sha256' |sha256sum --strict --status -c -
    for b in q l;do
        (cd "$b";grep -Fxq "REFERENCE_EPOCH_VERIFIED $b" COMPLETE
         sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    done
    show results/peak_reference_aperture_evolution_1790291/apertures.csv >apertures.csv
    ;;
sensitivity|timestep)
    roots=(q failed)
    ln -s "$base/runs/peak_z9_wide_parent9_82MvtRxJ" q
    (cd q;grep -Fxq 'PARENT_Z9_VERIFIED q' COMPLETE
     grep -Fxq 1795165 jobid.txt
     grep -Fxq 26dbffe2848686cdc0557f095e95118d4e11593f revision.txt
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256 logs.sha256)
    if [[ $mode == timestep ]];then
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
    else
        ln -s "$base/runs/peak_parent_z9_1790857" failed
        test -f failed/FAILED && test ! -e failed/COMPLETE || exit 1
        cmp failed/effective.nml q/effective.nml
        cmp failed/selection.json q/selection.json
        test failed/ic8 -ef q/ic8
        show results/peak_z9_log_1795130/sources.sha256 >reference.sha256
        (cd failed;sha256sum --strict --status -c "$out/reference.sha256" inputs.sha256)
    fi
    ;;
late)
    show tools/peak_z9_pair.sh >pair.sh
    bash pair.sh "$repo" "$base"
    paired=$base/analysis/peak_parent_growth_1798821
    (cd "$paired";grep -Fxq 'PARENT_GROWTH_VERIFIED late' COMPLETE
     grep -Fxq be5b5fd6ce7f63e382ef53b9decae81c407cc986 revision.txt
     cmp pair.sh "$out/pair.sh"
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$paired/apertures.csv" .
    ;;
*) exit 2 ;;
esac
readlink -f "${roots[@]}" >parents.txt
sha256sum job.sbatch revision.txt policy.txt parents.txt *.py *.tsv >inputs.sha256
if [[ $mode == early || $mode == late ]];then sha256sum apertures.csv >>inputs.sha256;fi
for b in "${roots[@]}";do
    sha256sum "$b/inputs.sha256" "$b"/output_00001/{info_00001.txt,data_00001.h5} >>inputs.sha256
    if [[ $b != failed ]];then sha256sum "$b/summary.json" >>inputs.sha256;fi
done
/home/kjhan/miniconda3/bin/python -sB peak_z9_flow.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 parents.txt summary.json >artifacts.sha256
echo "Z9_FLOW_VERIFIED $mode" >COMPLETE
