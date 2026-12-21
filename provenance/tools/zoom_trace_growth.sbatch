#!/bin/bash
#SBATCH --job-name=rar-trace-growth
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_trace_growth_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_trace_growth_%j.err
set -Eeuo pipefail
umask 077
module purge
module load python/3.11
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
kind=$2
out=$base/analysis/zoom_trace_growth_${kind}_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show zoom_trace_growth.sbatch)
cp "$0" job.sbatch
echo "$rev" >revision.txt
for script in zoom_trace_growth zoom_density_memory lcdm_g205_spatial_refinement_z49 lcdm_g434_trace_density;do show "$script.py" >"$script.py";done
output=00001
target=${kind%_resume}
case $kind in
control)
    l=peak_qpp_p3_epoch_l_1793175; q=peak_qpp_p3_epoch_q_1793174
    marker=QPP_P3_EPOCH_VERIFIED; hashes=full.sha256; finest=14 ;;
control_z84|control_z71)
    if [[ $kind == control_z84 ]]; then
        l=peak_qpp_p3_z84_l_1793479; q=peak_qpp_p3_z84_q_1793478
        output=00002; marker=QPP_P3_Z84_VERIFIED
    else
        l=peak_qpp_p3_z71_l_1793735; q=peak_qpp_p3_z71_q_1793734
        output=00003; marker=QPP_P3_Z71_VERIFIED
        if [[ $# == 3 ]];then
            [[ $3 =~ ^[0-9]+$ && $3 != 1793735 ]]
            l=peak_qpp_p3_z71_l_$3
            show peak_qpp_half_check.sh >half_check.sh
        fi
    fi
    hashes=full.sha256; finest=14
    ref=$base/analysis/zoom_trace_growth_control_1802154
    (cd "$ref"; grep -Fxq 'control TRACE_GROWTH_VERIFIED' COMPLETE
     sha256sum --strict --status -c artifacts.sha256 selection.sha256)
    cp "$ref/cells.csv" earlier.csv
    cp "$ref/growth.json" earlier.json ;;
g434|g451|g470|g1059|g487|g503|g434_resume|g451_resume|g470_resume)
    case $target in
        g434) seed_id=1802010; q_id=1803416; l_id=1803417 ;;
        g451) seed_id=1801685; q_id=1801899; l_id=1801900 ;;
        g470) seed_id=1801818; q_id=1802164; l_id=1802165 ;;
        g1059) seed_id=1802278; q_id=1803619; l_id=1803620 ;;
        g487) seed_id=1802632; q_id=1803621; l_id=1803622; stage_id=1802634 ;;
        g503) seed_id=1802633; q_id=1803623; l_id=1803624; stage_id=1802635 ;;
    esac
    hashes=checkpoint.sha256; finest=12
    if [[ $kind == *_resume ]]; then
        case $target in
            g434) l_id=1803527; q_id=1803525; first_growth=1803499 ;;
            g451) l_id=1802556; q_id=1802555; first_growth=1802155 ;;
            g470) l_id=1802777; q_id=1802776; first_growth=1802169 ;;
        esac
        l=${target}_resume_l_$l_id; q=${target}_resume_q_$q_id
        output=00002; marker=${target^^}_RESUMED_VERIFIED
        ref=$base/analysis/zoom_trace_growth_${target}_$first_growth
        (cd "$ref"; grep -Fxq "$target TRACE_GROWTH_VERIFIED" COMPLETE
         sha256sum --strict --status -c artifacts.sha256 selection.sha256)
        cp "$ref/cells.csv" earlier.csv
        cp "$ref/growth.json" earlier.json
    else
        l=${target}_epoch_l_$l_id; q=${target}_epoch_q_$q_id
        marker=${target^^}_EPOCH_VERIFIED
    fi
    seed=$base/initial_conditions/${target}_seed_pair_$seed_id
    (cd "$seed"; grep -Fxq "${target^^}_SHARED_NOISE_Z99_PAIR_VERIFIED" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    cp "$seed"/{points.txt,regions.json} . ;;
*) exit 2 ;;
esac
ln -s "$base/runs/$l" l
ln -s "$base/runs/$q" q
for b in l q;do
    (cd "$b"
     if [[ $kind == control_z71 && $b == l && $# == 3 ]];then
         bash "$out/half_check.sh" "$rev"
     else
         grep -Fxq "$marker $b" COMPLETE
     fi
     sha256sum --strict --status -c artifacts.sha256
     awk -v path="output_$output/data_$output.h5" '$2 == path' "$hashes" >"$out/$b-snapshot.sha256"
     test "$(wc -l <"$out/$b-snapshot.sha256")" = 1
     sha256sum --strict --status -c "$out/$b-snapshot.sha256")
done
case $kind in
 control|control_z84|control_z71) cmp {l,q}/site.json; sha256sum q/site.json >selection.sha256 ;;
 g434|g451|g470|g1059|g487|g503|g434_resume|g451_resume|g470_resume)
    for b in l q; do
        [[ "$b/ic$finest/ic_deltab" -ef "$seed/$b/ics/level_012/ic_deltab" ]]
        mask=$seed/$b/ics/level_012/ic_refmap
        if [[ $target == g487 || $target == g503 ]]; then
            stage=$base/initial_conditions/${target}_reader_inputs_$stage_id
            (cd "$stage"; grep -Fxq "${target^^}_PAIRED_READER_INPUTS_VERIFIED" COMPLETE
             sha256sum --strict --status -c artifacts.sha256
             grep -E "  $b/ic12/ic_refmap$" views.sha256 | sha256sum --strict --status -c -)
            mask=$stage/compact/$b/mask_012
        fi
        [[ "$b/ic$finest/ic_refmap" -ef "$mask" ]]
    done
    sha256sum points.txt regions.json >selection.sha256 ;;
esac
sha256sum *.py selection.sha256 {l,q}-snapshot.sha256 {l,q}/ic$finest/ic_{refmap,deltab} >inputs.sha256
if [[ $kind == control_z* || $kind == *_resume ]]; then
    cmp selection.sha256 "$ref/selection.sha256"
    sha256sum earlier.csv earlier.json >>inputs.sha256
fi
/home/kjhan/miniconda3/bin/python -sB zoom_trace_growth.py "$kind" "$output" >growth.json
/home/kjhan/miniconda3/bin/python -sB zoom_density_memory.py . >density_memory.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt inputs.sha256 growth.json cells.csv density_memory.json >artifacts.sha256
echo "$kind TRACE_GROWTH_VERIFIED" >COMPLETE
