#!/bin/bash
#SBATCH --job-name=rar-tensor
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=24G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_aperture_tensor_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_aperture_tensor_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_aperture_tensor_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_aperture_tensor.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
for p in peak_aperture_tensor peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
sha256sum *.py > inputs.sha256
{
    ln -s "$base/runs/peak_dual_series_1776625" q
    ln -s "$base/runs/peak_dual_newton_1777551" n
    grep -Fxq DUAL_SERIES_VERIFIED q/COMPLETE
    grep -Fxq DUAL_NEWTON_VERIFIED n/COMPLETE
    for d in q n;do (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256);done
    cmp q/ramses_final3d n/ramses_final3d
    sed 's/^ use_mond=.true.$/ use_mond=.false./' q/effective.nml | cmp - n/effective.nml
    for level in {8..14};do test "$(realpath q/ic$level)" = "$(realpath n/ic$level)";done
    sha256sum {q,n}/{full.sha256,artifacts.sha256,effective.nml} >> inputs.sha256
}
for pair in q:1777585 n:1777586; do
    label=${pair%:*}
    src=$base/analysis/peak_aperture_gravity_${pair#*:}
    (cd "$src";grep -Fxq APERTURE_GRAVITY_VERIFIED COMPLETE;grep -Fxq "${label}zoom" mode.txt;sha256sum --strict --status -c artifacts.sha256)
    cp "$src/gravity.tsv" "$label.tsv"
done
sha256sum q.tsv n.tsv >> inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_aperture_tensor.py "$2" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt q.tsv n.tsv tensor.tsv inputs.sha256 summary.json > artifacts.sha256
echo APERTURE_TENSOR_VERIFIED > COMPLETE
