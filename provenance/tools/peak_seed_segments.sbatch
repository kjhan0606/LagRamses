#!/bin/bash
#SBATCH --job-name=rar-seed-segments
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=12G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_seed_segments_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_seed_segments_%j.err
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
out=$base/analysis/peak_seed_segments_$SLURM_JOB_ID
mkdir "$out";cd "$out"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_seed_segments.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
echo "$2" > mode.txt
manifest=inputs.sha256
branches="q l"
case $2 in
pilot_newton|reference_newton|extended_newton)
    branches="q n"
    if [[ $2 == extended_newton ]];then
        ln -s "$base/runs/peak_dual_segment_1777535" q
        ln -s "$base/runs/peak_dual_newton_1778799" n
        grep -Fxq DUAL_L14_SEGMENT_VERIFIED q/COMPLETE
        grep -Fxq DUAL_NEWTON_EXTENDED_VERIFIED n/COMPLETE
        ln -s "$base/runs/peak_dual_series_1776625" original
        cmp original/ramses_final3d q/ramses_final3d
        (cd original;sha256sum --strict --status -c inputs.sha256 artifacts.sha256 full.sha256)
        test "$(realpath original/output_00001)" = "$(realpath q/output_00001)"
        for name in ic{8..14} ssp;do test "$(realpath original/$name)" = "$(realpath q/$name)";done
        sed -e 's/^ nrestart=1$/ nrestart=0/' -e '/^ informat="hdf5"$/d' q/effective.nml > fresh.nml
        sha256sum original/{inputs,artifacts,full}.sha256 fresh.nml >> inputs.sha256
    elif [[ $2 == pilot_newton ]];then
        ln -s "$base/runs/peak_dual_series_1776625" q
        ln -s "$base/runs/peak_dual_newton_1777551" n
        grep -Fxq DUAL_SERIES_VERIFIED q/COMPLETE
        grep -Fxq DUAL_NEWTON_VERIFIED n/COMPLETE
    else
        ln -s "$base/runs/peak_dual_series_1782177" q
        ln -s "$base/runs/peak_dual_newton_1782256" n
        grep -Fxq REFERENCE_SERIES_VERIFIED q/COMPLETE
        grep -Fxq REFERENCE_NEWTON_VERIFIED n/COMPLETE
    fi
    cmp q/ramses_final3d n/ramses_final3d
    source_nml=q/effective.nml
    if [[ $2 == extended_newton ]];then source_nml=fresh.nml;fi
    sed 's/^ use_mond=.true.$/ use_mond=.false./' "$source_nml" | cmp - n/effective.nml
    for name in ic{8..14} ssp;do test "$(realpath q/$name)" = "$(realpath n/$name)";done
    for d in q n;do
        (cd "$d";sha256sum --strict --status -c inputs.sha256)
        sha256sum "$d"/{effective.nml,inputs.sha256,full.sha256} >> inputs.sha256
    done ;;
initial)
    ln -s "$base/runs/peak_ledger_qrun_1781290" q
    ln -s "$base/runs/peak_ledger_run_1781289" l
    manifest=calibrated.sha256
    grep -Fxq 'REFERENCE_LEDGER_VERIFIED q' q/COMPLETE
    grep -Fxq 'REFERENCE_LEDGER_VERIFIED l' l/COMPLETE ;;
pilot)
    ln -s "$base/runs/peak_dual_series_1776625" q
    ln -s "$base/runs/peak_zoom_lepoch_1776871" l
    grep -Fxq DUAL_SERIES_VERIFIED q/COMPLETE
    grep -Fxq LCDM_ZOOM_EARLY_VERIFIED l/COMPLETE ;;
reference)
    [[ $3 =~ ^[0-9]+$ && $4 =~ ^[0-9]+$ ]]
    ln -s "$base/runs/peak_dual_series_$3" q
    ln -s "$base/runs/peak_zoom_lepoch_$4" l
    grep -Fxq REFERENCE_SERIES_VERIFIED q/COMPLETE
    grep -Fxq LCDM_REFERENCE_EARLY_VERIFIED l/COMPLETE ;;
*) exit 2 ;;
esac
for p in peak_seed_segments peak_velocity_gradient peak_common_increment peak_zoom_curl qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra lcdm_g205_spatial_refinement_z49 ramses_snapshot_units;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
git -C "$repo" show "$1:provenance/results/peak_pilot_l14_1775743/summary.json" > target.json
for d in $branches;do
    icmanifest=$manifest
    if [[ $d == q && $2 == extended_newton ]];then icmanifest="$out/original/inputs.sha256";fi
    (cd "$d";for field in refmap velbx velby velbz;do
        grep "  ic14/ic_$field$" "$icmanifest" | sha256sum --strict --status -c -
    done
    sha256sum --strict --status -c artifacts.sha256
    if [[ $d != l && $2 != initial ]];then sha256sum --strict --status -c full.sha256;fi)
    realpath "$d" >> paths.txt
    sha256sum "$d"/{artifacts.sha256,ic14/ic_velb?,ic14/ic_refmap} >> inputs.sha256
done
sha256sum *.py target.json paths.txt >> inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB peak_seed_segments.py "$2" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt mode.txt paths.txt inputs.sha256 summary.json > artifacts.sha256
echo "SEED_SEGMENTS_VERIFIED $2" > COMPLETE
