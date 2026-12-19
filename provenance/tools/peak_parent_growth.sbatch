#!/bin/bash
#SBATCH --job-name=rar-parent-growth
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_growth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_parent_growth_%j.err
set -Eeuo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?revision}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_parent_growth.sbatch")
out=$base/analysis/peak_parent_growth_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
case "$2" in
late)
    ln -s "$base/runs/peak_parent_z9_1790857" q
    ln -s "$base/runs/peak_parent_z9_1790858" l
    for b in q l;do
        (cd "$b";grep -Fxq 5619937c8578cc11f13f83371b2a4cd5aeb7cacb revision.txt
         grep -Fxq "PARENT_Z9_VERIFIED $b" COMPLETE
         sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    done
    cmp l/q_parent.sha256 q/artifacts.sha256 ;;
replay)
ln -s "$base/runs/peak_reference_epoch_1781089" q
ln -s "$base/runs/peak_reference_epoch_1781202" l
echo '92e6dc7c13bac0a6296a00a94f8df998b4310f54fa3f0ee4d3b9302d3023cfc9  q/artifacts.sha256
2ee6886db7fcd2fadbd44026eaf1b91355b050305f22bae93e43f9182e166671  l/artifacts.sha256' | sha256sum --strict --status -c -
for b in q l;do
    (cd "$b"; grep -Fxq "REFERENCE_EPOCH_VERIFIED $b" COMPLETE; sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done ;;
*) exit 2 ;;
esac
echo "$2" >mode.txt
git -C "$repo" show "$rev:provenance/results/peak_reference_aperture_evolution_1790291/apertures.csv" > earlier.csv
for name in peak_parent_growth peak_reference_aperture_evolution g434_matched_density lcdm_g434_mode_pairs rar_zoom_source \
    analyze_qumond_spherical_reference lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
for item in peak_reference_zoom_1781057/pilot.tsv peak_zoom_sites_1774962/catalog.tsv peak_reference_sites_1781061/values.npz;do
    git -C "$repo" show "$rev:provenance/results/$item" > "${item##*/}"
done
readlink -f q l > parents.txt
sha256sum revision.txt job.sbatch *.tsv *.npz *.py earlier.csv mode.txt parents.txt {q,l}/{inputs.sha256,artifacts.sha256,summary.json} > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_parent_growth.py
sha256sum --strict --status -c inputs.sha256
sha256sum revision.txt job.sbatch inputs.sha256 parents.txt apertures.csv populations.csv growth.json mode.txt > artifacts.sha256
echo "PARENT_GROWTH_VERIFIED $2" > COMPLETE
