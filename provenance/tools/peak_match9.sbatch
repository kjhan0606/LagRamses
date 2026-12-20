#!/bin/bash
#SBATCH --job-name=rar-peak-match
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_match9_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_match9_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge && module load python/3.11
unset PYTHONOPTIMIZE LD_LIBRARY_PATH PYTHONPATH
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_match9.sbatch)
out=$base/analysis/peak_match9_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "Read-only periodic peak matching. Mode $mode. No simulations, snapshots or backups. 1 GiB budget." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_match9 peak_z9_peaks peak_z9_flow lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show tools/$name.py >"$name.py"
done
show results/peak_z9_peaks_1797720/catalogue.npz >reference.npz
sha256sum job.sbatch revision.txt policy.txt *.py reference.npz >inputs.sha256
case "$mode" in
early)
    ln -s "$base/runs/peak_reference_epoch_1781089" q
    ln -s "$base/runs/peak_reference_epoch_1781202" l
    echo '92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  q/artifacts.sha256
2ee6886db7fcd2fadbd44026eaf1b91355b050305f22bae93e43f9182e166671  l/artifacts.sha256' |sha256sum --strict --status -c -
    for b in q l;do
        (cd "$b";grep -Fxq "REFERENCE_EPOCH_VERIFIED $b" COMPLETE
         sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
        sha256sum "$b"/{artifacts.sha256,summary.json} "$b"/output_00001/{info_00001.txt,data_00001.h5} >>inputs.sha256
    done
    ;;
pair|fine)
    if [[ $mode == pair ]];then id=1798823;else id=1797726;fi
    src=$base/analysis/peak_z9_peaks_$id
    (cd "$src"
     grep -Fxq "Z9_PEAKS_VERIFIED $mode" COMPLETE
     source_rev=79b34f88bd7db9f19bf063af48f6ddb8ac81a698
     if [[ $id == 1798823 ]];then source_rev=be5b5fd6ce7f63e382ef53b9decae81c407cc986;fi
     grep -Fxq "$source_rev" revision.txt
     cmp job.sbatch <(git -C "$repo" show "$(cat revision.txt):provenance/tools/peak_z9_peaks.sbatch")
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cmp peak_z9_peaks.py "$src/peak_z9_peaks.py"
    cp "$src/catalogue.npz" .
    sha256sum catalogue.npz "$src"/{inputs.sha256,artifacts.sha256} >>inputs.sha256
    ;;
*) exit 2 ;;
esac
/home/kjhan/miniconda3/bin/python -sB peak_match9.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt policy.txt job.sbatch inputs.sha256 summary.json controls.npz *.csv >artifacts.sha256
echo "PEAK_MATCH_VERIFIED $mode" >COMPLETE
