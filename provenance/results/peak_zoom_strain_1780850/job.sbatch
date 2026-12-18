#!/bin/bash
#SBATCH --job-name=rar-zoom-strain
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=18G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_strain_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_zoom_strain_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_zoom_strain.sbatch")
out=$base/analysis/peak_zoom_strain_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_zoom_strain peak_cut13_compare peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
sha256sum *.py > inputs.sha256
if [[ $2 == pair ]];then
    ln -s "$base/runs/peak_dual_series_1776625" q14
    ln -s "$base/runs/peak_dual_newton_1777551" n14
    ln -s "$base/runs/peak_cut13_series_1778153" q13
    ln -s "$base/runs/peak_cut13_series_1778154" n13
    grep -Fxq DUAL_SERIES_VERIFIED q14/COMPLETE
    grep -Fxq DUAL_NEWTON_VERIFIED n14/COMPLETE
    for m in q n;do
        grep -Fxq "CUT13_SERIES_VERIFIED $m" "${m}13/COMPLETE"
        for lev in {8..13};do test "$(realpath "${m}13/ic$lev")" = "$(realpath "${m}14/ic$lev")";done
    done
    for lev in {8..14};do test "$(realpath q14/ic$lev)" = "$(realpath n14/ic$lev)";done
    ln -s "$base/runs/peak_cut13_lcdm_1778200" l13
    ln -s "$base/runs/peak_zoom_lepoch_1776871" l14
    grep -Fxq CUT13_LCDM_EARLY_VERIFIED l13/COMPLETE
    grep -Fxq LCDM_ZOOM_EARLY_VERIFIED l14/COMPLETE
    for key in l13 l14 q13 q14 n13 n14;do
        manifest=full.sha256
        if [[ $key == l* ]];then manifest=artifacts.sha256;fi
        (cd "$key";grep -E '  output_00001/data_00001.h5$' "$manifest" | sha256sum --strict --status -c -)
        sha256sum "$key"/{summary.json,effective.nml,"$manifest"} >> inputs.sha256
        if grep -q 'godunov+sync lev=' "$key"/rank_*.log;then exit 1;fi
        if [[ $key == l* ]];then continue;fi

        cmp q14/ramses_final3d "$key/ramses_final3d"
        sha256sum "$key"/{artifacts.sha256,full.sha256,effective.nml} >> inputs.sha256
    done
else
    [[ $2 == test ]]
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_zoom_strain.py "$2" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json > artifacts.sha256
echo "ZOOM_STRAIN_VERIFIED $2" > COMPLETE
