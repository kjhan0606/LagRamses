#!/bin/bash
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_epoch_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_epoch_overlap_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_epoch_overlap.sbatch")
out=$base/analysis/peak_epoch_overlap_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
case "$2" in
    pilot)
        ln -s "$base/runs/peak_parent_qepoch_minmod_1774530" q
        ln -s "$base/runs/peak_parent_lepoch_1780511" l
        grep -Fxq Q100_EPOCH_VERIFIED q/COMPLETE
        grep -Fxq LCDM100_LIMITED_HALF_VERIFIED l/COMPLETE
        rates=peak_zoom_apertures_1774990;;
    matched)
        ln -s "$base/runs/peak_qfixed_target_1780480" q
        ln -s "$base/analysis/peak_quarter_recover_1781200" l
        grep -Fxq Q_FIXED_TARGET_VERIFIED q/COMPLETE
        grep -Fxq LCDM100_LIMITED_QUARTER_VERIFIED l/COMPLETE
        rates=peak_zoom_apertures_1774990;;
    reference)
        ln -s "$base/runs/peak_reference_epoch_1781089" q
        ln -s "$base/runs/peak_reference_epoch_1781202" l
        for b in q l;do grep -Fxq "REFERENCE_EPOCH_VERIFIED $b" "$b/COMPLETE";done
        rates=peak_reference_sites_1781061;;
    *) exit 2;;
esac
for b in q l;do
    (cd "$b";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
git -C "$repo" show "$rev:provenance/results/peak_zoom_sites_1774962/catalog.tsv" > catalog.tsv
git -C "$repo" show "$rev:provenance/results/$rates/values.npz" > values.npz
git -C "$repo" archive "$rev" provenance/tools/{peak_epoch_overlap,g434_matched_density,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum catalog.tsv values.npz provenance/tools/*.py {q,l}/{inputs.sha256,artifacts.sha256,summary.json} > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_epoch_overlap.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 contrasts.npz summary.json > artifacts.sha256
echo "EPOCH_OVERLAP_VERIFIED $2" > COMPLETE
