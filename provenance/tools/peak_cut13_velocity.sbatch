#!/bin/bash
#SBATCH --job-name=rar-cut13-dv
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_velocity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_cut13_velocity_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_cut13_velocity.sbatch")
out=$base/analysis/peak_cut13_velocity_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_cut13_velocity peak_cut13_compare peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
sha256sum *.py > inputs.sha256
if [[ $2 == pair ]];then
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
    for lev in {8..14};do test "$(realpath q14/ic$lev)" = "$(realpath n14/ic$lev)";done
    for key in q13 q14 n13 n14;do
        (cd "$key";sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
        cmp q14/ramses_final3d "$key/ramses_final3d"
        sha256sum "$key"/{artifacts.sha256,full.sha256,effective.nml} >> inputs.sha256
    done
else
    [[ $2 == test ]]
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_cut13_velocity.py "$2" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch summary.json > artifacts.sha256
echo "CUT13_VELOCITY_VERIFIED $2" > COMPLETE
