#!/bin/bash
#SBATCH --job-name=rar-strain-time
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=18G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_strain_growth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_strain_growth_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_strain_growth.sbatch")
out=$base/analysis/peak_strain_growth_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cp "$0" job.sbatch
echo "$1" > revision.txt
for name in peak_strain_growth peak_zoom_strain peak_cut13_compare peak_common_increment peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$name.py" > "$name.py"
done
sha256sum *.py > inputs.sha256
mkdir early
case $2 in
13)
    ln -s "$base/runs/peak_cut13_series_1778781" q13
    ln -s "$base/runs/peak_cut13_series_1778798" n13
    grep -Fxq 'CUT13_EXTENDED_VERIFIED q' q13/COMPLETE
    grep -Fxq 'CUT13_EXTENDED_VERIFIED n' n13/COMPLETE ;;
14)
    ln -s "$base/runs/peak_dual_segment_1777535" q14
    ln -s "$base/runs/peak_dual_newton_1778799" n14
    grep -Fxq DUAL_L14_SEGMENT_VERIFIED q14/COMPLETE
    grep -Fxq DUAL_NEWTON_EXTENDED_VERIFIED n14/COMPLETE ;;
*) exit 1 ;;
esac
for model in q n;do
    key=$model$2
    ln -s "$(realpath "$base/analysis/peak_zoom_strain_1780850/$key")" "early/$key"
    for d in "$key" "early/$key";do
        (cd "$d";sha256sum --strict --status -c artifacts.sha256 full.sha256)
        cmp "q$2/ramses_final3d" "$d/ramses_final3d"
        sha256sum "$d"/{summary.json,effective.nml,artifacts.sha256,full.sha256} >> inputs.sha256
        for ((k=8;k<=$2;k++));do test "$(realpath "$d/ic$k")" = "$(realpath "n$2/ic$k")";done
        if grep -q 'godunov+sync lev=' "$d"/rank_*.log;then exit 1;fi
    done
done
cmp "n$2/effective.nml" <(sed -e 's/^ use_mond=.true.$/ use_mond=.false./' -e 's/^ nrestart=1$/ nrestart=0/' -e '/^ informat="hdf5"$/d' "q$2/effective.nml")
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB peak_strain_growth.py "$2" > growth.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 revision.txt job.sbatch growth.json > artifacts.sha256
echo "STRAIN_GROWTH_VERIFIED $2" > COMPLETE
