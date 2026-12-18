#!/bin/bash
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_dense_scales_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_dense_scales_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_dense_scales.sbatch")
out=$base/analysis/peak_dense_scales_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
case "$2" in
    pilot) id=1781110;;
    matched) id=1781118;;
    reference) id=1781117;;
    *) exit 2;;
esac
prior=$base/analysis/peak_epoch_overlap_$id
(cd "$prior";grep -Fxq "EPOCH_OVERLAP_VERIFIED $2" COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
cp "$prior/summary.json" baseline.json
for b in q l;do
    ln -s "$(realpath "$prior/$b")" "$b"
    (cd "$b";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
done
git -C "$repo" archive "$rev" provenance/tools/{peak_dense_scales,g434_matched_density,lcdm_g434_mode_pairs,rar_zoom_source,analyze_qumond_spherical_reference,lcdm_g205_spatial_refinement_z49,ramses_snapshot_units}.py | tar -xf -
sha256sum baseline.json provenance/tools/*.py {q,l}/{inputs.sha256,artifacts.sha256} "$prior/artifacts.sha256" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB provenance/tools/peak_dense_scales.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json > artifacts.sha256
echo "DENSE_SCALES_VERIFIED $2" > COMPLETE
