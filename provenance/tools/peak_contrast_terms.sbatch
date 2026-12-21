#!/bin/bash
#SBATCH --job-name=rar-terms
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_contrast_terms_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_contrast_terms_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
site=$2
mode=$3
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_contrast_terms.sbatch")
analysis=${4:-peak_contrast_terms}
[[ $analysis == peak_contrast_terms || $analysis == peak_mass_history || $analysis == peak_shell_contraction || $analysis == peak_zoom_dirichlet || $analysis == peak_gas_translation ]]
if [[ $analysis == peak_gas_translation ]];then [[ $mode == early ]];fi
out=$base/analysis/${analysis}_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
cp "$0" job.sbatch
echo "$rev" >revision.txt
for name in peak_contrast_terms peak_density_growth peak_seed_force_audit peak_mass_weights peak_eint_gate peak_paired_shells lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" >"$name.py"
done
stage(){
    local d=$site/$1
    ln -s "$base/runs/$2" "$d"
    grep -Fxq "$3" "$d/COMPLETE"
    (cd "$d";sha256sum --strict --status -c artifacts.sha256
     if [[ -f full.sha256 ]];then sha256sum --strict --status -c full.sha256
     else grep -q 'output_00001/data_00001.h5$' artifacts.sha256;fi)
    sha256sum "$d"/{artifacts.sha256,inputs.sha256,COMPLETE} >>inputs.sha256
    echo "$1 $2" >>sources.txt
}
case $site in
    l_PP) meta=peak_reference_zoom_1781057 ;;
    q_PP) meta=peak_qpp_zoom_1790373 ;;
    *) exit 2 ;;
esac
mkdir "$site"
git -C "$repo" show "$rev:provenance/results/$meta/summary.json" >"$site/summary.json"
ref=peak_paired_shells_1790573
case "$site-$mode" in
    l_PP-pilot)
        ref=peak_shell_resolution_1790617
        stage initial peak_dual_series_1776625 DUAL_SERIES_VERIFIED
        stage q peak_dual_segment_1777535 DUAL_L14_SEGMENT_VERIFIED
        stage n peak_dual_newton_1778799 DUAL_NEWTON_EXTENDED_VERIFIED
        stage l peak_zoom_lepoch_1779077 LCDM_ZOOM_SEGMENT_VERIFIED ;;
    l_PP-early)
        stage q peak_dual_series_1782177 REFERENCE_SERIES_VERIFIED
        stage n peak_dual_newton_1782256 REFERENCE_NEWTON_VERIFIED
        stage l peak_zoom_lepoch_1782345 LCDM_REFERENCE_EARLY_VERIFIED ;;
    l_PP-late)
        stage initial peak_dual_series_1782177 REFERENCE_SERIES_VERIFIED
        stage q peak_calibrated_segment_1789254 REFERENCE_DUAL_L14_SEGMENT_VERIFIED
        stage n peak_n160_1790673 'NEWTON_STEP160_VERIFIED l_PP'
        stage l peak_calibrated_lsegment_1782492 LCDM_REFERENCE_SEGMENT_VERIFIED ;;
    q_PP-late)
        stage initial peak_qpp_early_q_1790529 'QPP_EARLY_VERIFIED q'
        stage q peak_qpp_segment_1790641 QPP_SEGMENT_VERIFIED
        stage n peak_n160_1790674 'NEWTON_STEP160_VERIFIED q_PP'
        stage l peak_qpp_lsegment_1790654 QPP_LCDM_SEGMENT_VERIFIED
        for m in q l initial;do cmp "$site/$m/site.json" "$site/summary.json";done ;;
    l_PP-320)
        stage initial peak_dual_series_1782177 REFERENCE_SERIES_VERIFIED
        git -C "$repo" show "$rev:provenance/tools/peak_q320_stage.sh" >peak_q320_stage.sh
        source ./peak_q320_stage.sh "${5:-1789313}" "${6:-1789434}" ql
        stage q "$route_dir" Q320_VERIFIED
        stage n peak_n320_12Wx2VMm 'NEWTON_STEP320_VERIFIED l_PP'
        stage l "$route_l_dir" LCDM_REFERENCE_SEGMENT_VERIFIED
        grep -Fxq 1791919 "$site/n/jobid.txt"
        nparent=$base/runs/peak_n160_1790673 ;;
    q_PP-320)
        stage initial peak_qpp_early_q_1790529 'QPP_EARLY_VERIFIED q'
        source <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_320_source.sh") "${5:-original}" ql
        stage q "$q_run" QPP_320_VERIFIED
        stage n peak_n320_Hw7fIEZA 'NEWTON_STEP320_VERIFIED q_PP'
        stage l "$l_run" QPP_LCDM_320_VERIFIED
        for m in q l initial;do cmp "$site/$m/site.json" "$site/summary.json";done
        test "$site/q/output_00002" -ef "$base/runs/peak_qpp_segment_1790641/output_00002"
        grep -Fxq 1791920 "$site/n/jobid.txt"
        nparent=$base/runs/peak_n160_1790674 ;;
    q_PP-early)
        # The first archive predates the q_PP outputs and contains only its ICs.
        ref=peak_paired_shells_1790607
        git -C "$repo" show "$rev:provenance/results/$ref/COMPLETE" | grep -Fxq 'PAIRED_SHELLS_VERIFIED early'
        stage q peak_qpp_early_q_1790529 'QPP_EARLY_VERIFIED q'
        stage n peak_qpp_early_n_1790597 'QPP_EARLY_VERIFIED n'
        stage l peak_qpp_early_l_1790530 'QPP_EARLY_VERIFIED l'
        for m in q l n;do cmp "$site/$m/site.json" "$site/summary.json";done ;;
    *) exit 2 ;;
esac
start=$site/q
if [[ $mode != early ]];then
    start=$site/initial
    if [[ $mode == 320 ]];then
        test "$site/n/output_00001" -ef "$nparent/output_00001"
        grep -Fxq "NEWTON_STEP160_VERIFIED $site" "$nparent/COMPLETE"
        grep -Fxq ' use_mond=.false.' "$site/n/effective.nml"
        grep -Fxq ' use_mond=.true.' "$site/q/effective.nml"
        (cd "$site/n";sha256sum --strict --status -c inputs.sha256)
        (cd "$nparent";sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
        sha256sum "$nparent"/{inputs,artifacts}.sha256 >>inputs.sha256
        for model in q n;do
            (cd "$site/$model";grep '  ic[0-9]' "$out/$start/inputs.sha256" | sha256sum --strict --status -c -)
        done
    else
        test "$site/q/output_00001" -ef "$start/output_00001"
    fi
    cmp "$site/q/ramses_final3d" "$start/ramses_final3d"
    test "$site/q/ic14/ic_deltab" -ef "$start/ic14/ic_deltab"
fi
cmp "$site/q/ramses_final3d" "$site/n/ramses_final3d"
test "$(grep -c '  ic[0-9]' "$start/inputs.sha256")" = 70
nfields=${nparent:-$site/n}
cmp <(grep '  ic[0-9]' "$start/inputs.sha256"|sort) <(grep '  ic[0-9]' "$nfields/inputs.sha256"|sort)
for dir in "$start" "$site/l" "$nfields";do
    (cd "$dir";grep '  ic14/ic_deltab$' inputs.sha256|sha256sum --strict --status -c -)
    sha256sum "$dir/ic14/ic_deltab" >>inputs.sha256
done
if [[ $analysis == peak_shell_contraction || $analysis == peak_gas_translation ]];then
    [[ $mode == early || $mode == late || $mode == 320 ]]
    if [[ $analysis == peak_gas_translation ]];then
        git -C "$repo" show "$rev:provenance/tools/peak_gas_translation.py" >peak_gas_translation.py
        if [[ $site == l_PP ]];then id=1790883;else id=1790887;fi
        git -C "$repo" show "$rev:provenance/results/peak_mass_history_$id/summary.json" >mass.json
        sha256sum mass.json >>inputs.sha256
    fi
    for name in peak_shell_contraction peak_radial_velocity ramses_snapshot_units;do
        git -C "$repo" show "$rev:provenance/tools/$name.py" >"$name.py"
    done
    git -C "$repo" show "$rev:provenance/results/peak_radial_velocity_1790832/summary.json" >reference.json
    for dir in "$start" "$site/l" "$nfields";do
        (cd "$dir";grep -E '  ic14/ic_velb[xyz]$' inputs.sha256|sha256sum --strict --status -c -)
        sha256sum "$dir"/ic14/ic_velb{x,y,z} >>inputs.sha256
    done
    for key in ic_deltab ic_velbx ic_velby ic_velbz;do
        test "$start/ic14/$key" -ef "$site/q/ic14/$key"
    done
    grep -Fxq ' use_mond=.true.' "$site/q/effective.nml"
    grep -Fxq ' use_mond=.false.' "$site/n/effective.nml"
elif [[ $analysis == peak_mass_history || $analysis == peak_zoom_dirichlet ]];then
    [[ $mode == early || $mode == late || $mode == 320 ]]
    if [[ $site == l_PP ]];then id=1790840;else id=1790843;fi
    volume=$base/analysis/peak_common_volume_$id
    (cd "$volume"; grep -Fxq "COMMON_VOLUME_VERIFIED $site early" COMPLETE
     grep -Fxq a1dfaf36afae97eb7a7e31f3b2e9c4ab9f72b378 revision.txt
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    if [[ $mode == early ]];then
        test "$volume/q" -ef "$site/q"
        test "$volume/run" -ef "$site/l"
        grep -Fxq ' use_mond=.true.' "$site/q/effective.nml"
        sed 's/^ use_mond=\.true\.$/ use_mond=.false./' "$site/q/effective.nml" | cmp - "$site/n/effective.nml"
    fi
    cp "$volume/summary.json" reference.json
    echo "volume $id" >>sources.txt
    if [[ $analysis == peak_zoom_dirichlet ]];then
        extra=(peak_zoom_dirichlet)
    else
        extra=(peak_mass_history peak_common_volume peak_zoom_clear_radius)
    fi
    for name in "${extra[@]}" ramses_snapshot_units;do
        git -C "$repo" show "$rev:provenance/tools/$name.py" >"$name.py"
    done
else
    git -C "$repo" show "$rev:provenance/results/$ref/summary.json" >reference.json
fi
sha256sum *.py "$site/summary.json" reference.json sources.txt revision.txt job.sbatch >>inputs.sha256
if [[ -f qpp_route.sha256 ]]; then sha256sum --strict --status -c qpp_route.sha256; sha256sum qpp_route.sha256 >>inputs.sha256; fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -sB "$analysis.py" "$site" "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 sources.txt revision.txt job.sbatch summary.json >artifacts.sha256
if [[ $analysis == peak_shell_contraction ]];then
    echo "SHELL_CONTRACTION_MEASURED $site $mode" >COMPLETE
elif [[ $analysis == peak_gas_translation ]];then
    echo "GAS_TRANSLATION_MEASURED $site $mode" >COMPLETE
elif [[ $analysis == peak_mass_history ]];then
    echo "MASS_HISTORY_VERIFIED $site $mode" >COMPLETE
elif [[ $analysis == peak_zoom_dirichlet ]];then
    echo "ZOOM_DIRICHLET_VERIFIED $site $mode" >COMPLETE
else
    echo "CONTRAST_TERMS_VERIFIED $site $mode" >COMPLETE
fi
