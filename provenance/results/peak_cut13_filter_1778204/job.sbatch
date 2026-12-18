#!/bin/bash
#SBATCH --job-name=rar-cut13-filter
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_filter_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_filter_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_cut13_filter.sbatch")
out=$base/analysis/peak_cut13_filter_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_cut13_filter peak_cut13_compare peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
sha256sum *.py > inputs.sha256
if [[ $2 == qn ]];then
    ln -s "$base/runs/peak_dual_series_1776625" q14
    ln -s "$base/runs/peak_dual_newton_1777551" n14
    ln -s "$base/runs/peak_cut13_series_$3" q13
    ln -s "$base/runs/peak_cut13_series_$4" n13
    grep -Fxq DUAL_SERIES_VERIFIED q14/COMPLETE
    grep -Fxq DUAL_NEWTON_VERIFIED n14/COMPLETE
    for m in q n;do
        grep -Fxq "CUT13_SERIES_VERIFIED $m" "${m}13/COMPLETE"
        for lev in {8..13};do test "$(realpath "${m}13/ic$lev")" = "$(realpath "${m}14/ic$lev")";done
    done
    for key in q13 q14 n13 n14;do
        (cd "$key";sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
        cmp q14/ramses_final3d "$key/ramses_final3d"
        sha256sum "$key"/{artifacts.sha256,full.sha256,effective.nml} >> inputs.sha256
    done
else
    [[ $2 == l || $2 == check ]]
    ln -s "$base/runs/peak_zoom_lepoch_1776871" l14
    grep -Fxq LCDM_ZOOM_EARLY_VERIFIED l14/COMPLETE
    (cd l14;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    sha256sum l14/{artifacts.sha256,effective.nml} >> inputs.sha256
    if [[ $2 == l ]];then
        ln -s "$base/runs/peak_cut13_lcdm_$3" l13
        grep -Fxq CUT13_LCDM_EARLY_VERIFIED l13/COMPLETE
        (cd l13;sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
        cmp l14/ramses_final3d l13/ramses_final3d
        for lev in {8..13};do test "$(realpath "l13/ic$lev")" = "$(realpath "l14/ic$lev")";done
        sha256sum l13/{artifacts.sha256,effective.nml} >> inputs.sha256
    fi
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_cut13_filter.py "$2" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json > artifacts.sha256
echo "CUT13_FILTER_VERIFIED $2" > COMPLETE
