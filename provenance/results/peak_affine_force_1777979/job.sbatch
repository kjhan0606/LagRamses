#!/bin/bash
#SBATCH --job-name=rar-affine
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=32G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_affine_force_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_affine_force_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_affine_force_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_affine_force.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
echo "$2" > mode.txt
for p in peak_affine_force peak_triple_increment peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
sha256sum *.py > inputs.sha256
if [[ $2 == triple ]];then
    git -C "$repo" show "$1:provenance/results/peak_triple_increment_1777761/summary.json" > reference.json
    sha256sum reference.json >> inputs.sha256
    ln -s "$base/runs/peak_dual_series_1776625" q
    ln -s "$base/runs/peak_zoom_lepoch_1776871" l
    grep -Fxq DUAL_SERIES_VERIFIED q/COMPLETE
    grep -Fxq LCDM_ZOOM_EARLY_VERIFIED l/COMPLETE
    (cd q;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
    (cd l;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    for level in {8..14};do
        cmp -i 52 q/ic$level/ic_pvar_00014 l/ic$level/ic_pvar_00013
    done
    sha256sum q/full.sha256 {l,q}/{artifacts.sha256,effective.nml} >> inputs.sha256
    ln -s "$base/runs/peak_dual_newton_1777551" n
    grep -Fxq DUAL_SERIES_VERIFIED q/COMPLETE
    grep -Fxq DUAL_NEWTON_VERIFIED n/COMPLETE
    for d in q n;do (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256);done
    cmp q/ramses_final3d n/ramses_final3d
    sed 's/^ use_mond=.true.$/ use_mond=.false./' q/effective.nml | cmp - n/effective.nml
    for level in {8..14};do test "$(realpath q/ic$level)" = "$(realpath n/ic$level)";done
    sha256sum {q,n}/{full.sha256,artifacts.sha256,effective.nml} >> inputs.sha256
else
    [[ $2 == test ]]
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_affine_force.py "$2" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt mode.txt inputs.sha256 summary.json > artifacts.sha256
echo AFFINE_FORCE_VERIFIED > COMPLETE
