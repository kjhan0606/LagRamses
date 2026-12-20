#!/bin/bash
#SBATCH --job-name=rar-short-compare
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_compare_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_short_compare_%j.err
set -Eeuo pipefail
umask 077
module purge && module load python/3.11
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
[[ $rev =~ ^[0-9a-f]{40}$ && ( $mode == reference || $mode == paired ) ]]
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_short_compare.sbatch)
root=$base/analysis/peak_short_compare_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 1073741824
echo "$mode z99 to z48.98 fields and growth. Read only. No snapshots or backups. Allow 1 GiB." >policy.txt
cp "$0" job.sbatch
echo "$rev" >revision.txt
ln -s "$base/runs/peak_reference_epoch_1781089" q
ln -s "$base/runs/peak_reference_epoch_1781202" l
echo '92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  q/artifacts.sha256
2ee6886db7fcd2fadbd44026eaf1b91355b050305f22bae93e43f9182e166671  l/artifacts.sha256' | sha256sum --strict --status -c -
for b in q l;do
    (cd "$b"; grep -Fxq "REFERENCE_EPOCH_VERIFIED $b" COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    if [[ $mode == paired ]];then
        short=$base/runs/peak_short_1794801_${b}_epoch
        (cd "$short"; grep -Fxq "SHORT_EPOCH_VERIFIED $b" COMPLETE;sha256sum --strict --status -c artifacts.sha256 products.sha256 inputs.sha256)
        # These two runs predate the Newtonian control. Verify the submitted script.
        source_rev=b0b4b227ac9922b5ef65d4e50aac16027f602224
        grep -Fxq "$source_rev" "$short/revision.txt"
        cmp "$short/job.sbatch" <(git -C "$repo" show "$source_rev:provenance/tools/peak_short_run.sbatch")
        cmp "$short/effective.nml" "$b/effective.nml"
        cmp "$short/ramses_final3d" "$b/ramses_final3d"
        ln -s "$short" "${b}_short"
        sha256sum "$short"/{artifacts.sha256,products.sha256,jobid.txt} >>inputs.sha256
    fi
done
for name in peak_short_compare peak_reference_aperture_evolution g434_matched_density lcdm_g434_mode_pairs rar_zoom_source analyze_qumond_spherical_reference lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    show "tools/$name.py" >"$name.py"
done
for item in peak_reference_zoom_1781057/pilot.tsv peak_zoom_sites_1774962/catalog.tsv peak_reference_aperture_evolution_1790291/apertures.csv;do
    show "results/$item" >"${item##*/}"
done
sha256sum job.sbatch policy.txt revision.txt *.tsv apertures.csv *.py {q,l}/{inputs.sha256,artifacts.sha256} >>inputs.sha256
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python3 -IsB peak_short_compare.py "$mode"
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch policy.txt inputs.sha256 peak_short_compare.py sites.csv stats.json >artifacts.sha256
echo "PEAK_SHORT_MEASURED_$mode" >COMPLETE
