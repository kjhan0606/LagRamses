#!/bin/bash
#SBATCH --job-name=rar-z9-gravity
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_gravity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_z9_gravity_%j.err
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
cmp "$0" <(show tools/peak_z9_gravity.sbatch)
out=$base/analysis/peak_z9_gravity_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Matched peculiar gravity and gas compression. Mode $mode. No simulation, snapshots or backups. 1 GiB allowance." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_l13_matter lcdm_g434_trace_density lcdm_g434_music_replay peak_uniform_force peak_z9_gravity peak_z9_peaks peak_z9_flow lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show tools/$name.py >"$name.py"
done
show results/peak_z9_peaks_1797720/catalogue.npz >reference.npz
show results/peak_reference_zoom_1781057/pilot.tsv >pilot.tsv
roots=(q l)
case "$mode" in
early)
    ln -s "$base/runs/peak_reference_epoch_1781089" q
    ln -s "$base/runs/peak_reference_epoch_1781202" l
    echo '92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  q/artifacts.sha256
2ee6886db7fcd2fadbd44026eaf1b91355b050305f22bae93e43f9182e166671  l/artifacts.sha256' |sha256sum --strict --status -c -
    for b in q l;do
        (cd "$b";grep -Fxq "REFERENCE_EPOCH_VERIFIED $b" COMPLETE
         sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    done
    ;;
q|pair|fine)
    case "$mode" in
        q) id=1797720;roots=(q) ;;
        pair) id=1798823 ;;
        fine) id=1797726;roots=(fine) ;;
    esac
    src=$base/analysis/peak_z9_peaks_$id
    (cd "$src"
     grep -Fxq "Z9_PEAKS_VERIFIED $mode" COMPLETE
     source_rev=79b34f88bd7db9f19bf063af48f6ddb8ac81a698
     if [[ $id == 1798823 ]];then source_rev=be5b5fd6ce7f63e382ef53b9decae81c407cc986;fi
     grep -Fxq "$source_rev" revision.txt
     cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_z9_peaks.sbatch")
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp pilot.tsv "$src/pilot.tsv"
    for b in "${roots[@]}";do ln -s "$(realpath "$src/$b")" "$b";done
    ;;
*) exit 2 ;;
esac
readlink -f "${roots[@]}" >parents.txt
sha256sum job.sbatch revision.txt policy.txt *.py reference.npz pilot.tsv parents.txt >inputs.sha256
for b in "${roots[@]}";do
    (cd "$b";sha256sum --strict --status -c artifacts.sha256; if test -f logs.sha256;then sha256sum --strict --status -c logs.sha256;fi)
    sha256sum "$b"/{artifacts.sha256,summary.json,rank_0.log} "$b"/output_00001/{info_00001.txt,data_00001.h5} >>inputs.sha256
done
/home/kjhan/miniconda3/bin/python -sB peak_z9_gravity.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 parents.txt summary.json >artifacts.sha256
echo "Z9_GRAVITY_VERIFIED $mode" >COMPLETE
