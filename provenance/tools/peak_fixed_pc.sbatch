#!/bin/bash
#SBATCH --job-name=rar-fixed-pc
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_fixed_pc_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_fixed_pc_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_fixed_pc_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_fixed_pc.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
for p in peak_fixed_pc peak_aperture peak_cut13_compare peak_common_increment peak_zoom_curl lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
case $2 in
early)
    lo=1778200;hi=1776871;tag=EARLY
    git -C "$repo" show "$1:provenance/results/peak_cut13_sync_1778771/epoch.txt" > epoch.txt
    git -C "$repo" show "$1:provenance/results/peak_cut13_localforce_1778547/forces.csv" > reference.csv
    sha256sum reference.csv > inputs.sha256
    ln -s "$base/runs/peak_dual_series_1776625" q14
    ln -s "$base/runs/peak_dual_newton_1777551" n14
    ln -s "$base/runs/peak_cut13_series_1778153" q13
    ln -s "$base/runs/peak_cut13_series_1778154" n13
    grep -Fxq DUAL_SERIES_VERIFIED q14/COMPLETE
    grep -Fxq DUAL_NEWTON_VERIFIED n14/COMPLETE
    for b in q n;do
        grep -Fxq "CUT13_SERIES_VERIFIED $b" "${b}13/COMPLETE"
        for d in "${b}13" "${b}14";do
            (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
            sha256sum "$d"/{artifacts.sha256,full.sha256} >> inputs.sha256
        done
    done ;;
segment)
    lo=$3;hi=$4;tag=SEGMENT
    [[ $lo =~ ^[0-9]+$ && $hi =~ ^[0-9]+$ ]]
    src=$base/analysis/peak_cut13_sync_1778772
    (cd "$src";grep -Fxq 'CUT13_TARGET_VERIFIED 160' COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$src/epoch.txt" .
    sha256sum "$src/artifacts.sha256" > inputs.sha256 ;;
qsegment)
    src=$base/analysis/peak_zoom_sync_1778577
    (cd "$src";grep -Fxq 'LCDM_TARGET_VERIFIED 160' COMPLETE;sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$src/epoch.txt" .
    sha256sum "$src/artifacts.sha256" > inputs.sha256
    ln -s "$base/runs/peak_cut13_series_1778781" q13
    ln -s "$base/runs/peak_dual_segment_1777535" q14
    grep -Fxq 'CUT13_EXTENDED_VERIFIED q' q13/COMPLETE
    grep -Fxq DUAL_L14_SEGMENT_VERIFIED q14/COMPLETE
    cmp q13/ramses_final3d q14/ramses_final3d
    for d in q13 q14;do
        (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
        sha256sum "$d"/{artifacts.sha256,full.sha256,summary.json} >> inputs.sha256
    done ;;
nsegment)
    ln -s "$base/runs/peak_cut13_series_1778798" n13
    ln -s "$base/runs/peak_dual_newton_1778799" n14
    grep -Fxq 'CUT13_EXTENDED_VERIFIED n' n13/COMPLETE
    grep -Fxq DUAL_NEWTON_EXTENDED_VERIFIED n14/COMPLETE
    cmp n13/ramses_final3d n14/ramses_final3d
    for d in n13 n14;do
        (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
        grep -Fxq ' use_mond=.false.' "$d/effective.nml"
        sha256sum "$d"/{artifacts.sha256,full.sha256,summary.json} >> inputs.sha256
    done
    /home/kjhan/miniconda3/bin/python -IsB -c 'import json;print(json.load(open("n13/summary.json"))["aexp"][159])' > epoch.txt ;;
*) exit 2 ;;
esac
if [[ $2 == early || $2 == segment ]];then
    ln -s "$base/runs/peak_zoom_lepoch_$hi" l14
    ln -s "$base/runs/peak_cut13_lcdm_$lo" l13
    grep -Fxq "LCDM_ZOOM_${tag}_VERIFIED" l14/COMPLETE
    grep -Fxq "CUT13_LCDM_${tag}_VERIFIED" l13/COMPLETE
    if [[ $tag == SEGMENT ]];then
        cmp "$src/candidate.nml" l13/effective.nml
        cmp "$src/l14.nml" l14/effective.nml
    fi
    for d in l13 l14;do
        (cd "$d";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
        sha256sum "$d"/{artifacts.sha256,summary.json} >> inputs.sha256
    done
fi
sha256sum *.py epoch.txt >> inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_fixed_pc.py > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 summary.json vectors.npz > artifacts.sha256
echo FIXED_PC_VERIFIED > COMPLETE
