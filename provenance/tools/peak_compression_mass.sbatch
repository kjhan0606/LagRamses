#!/bin/bash
#SBATCH --job-name=rar-gas-excess
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_compression_mass_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_compression_mass_%j.err
set -Eeuo pipefail
module purge
module load python/3.11
umask 077
ulimit -c 0
unset PYTHONPATH PYTHONOPTIMIZE LD_LIBRARY_PATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
site=$2
step=$3
show(){ git -C "$repo" show "$rev:provenance/$1"; }
cmp "$0" <(show tools/peak_compression_mass.sbatch)
out=$base/analysis/peak_compression_mass_$SLURM_JOB_ID
mkdir "$out";cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
for tool in peak_compression_mass peak_mass_weights peak_eint_gate peak_paired_shells peak_seed_force_audit peak_density_growth ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    show "tools/$tool.py" > "$tool.py"
done
case "$site" in
    l_PP) meta=peak_reference_zoom_1781057; ref=1790883
          first=peak_dual_series_1782177; second=peak_dual_newton_1782256
          first_marker=REFERENCE_SERIES_VERIFIED; second_marker=REFERENCE_NEWTON_VERIFIED
          q=peak_calibrated_segment_1789254; n=peak_n160_1790673; tag=REFERENCE_DUAL_L14_SEGMENT_VERIFIED
          n320=peak_n320_12Wx2VMm; tag320=Q320_VERIFIED ;;
    q_PP) meta=peak_qpp_zoom_1790373; ref=1790887
          first=peak_qpp_early_q_1790529; second=peak_qpp_early_n_1790597
          first_marker='QPP_EARLY_VERIFIED q'; second_marker='QPP_EARLY_VERIFIED n'
          q=peak_qpp_segment_1790641; n=peak_n160_1790674; tag=QPP_SEGMENT_VERIFIED
          n320=peak_n320_Hw7fIEZA; tag320=QPP_320_VERIFIED ;;
    *) exit 2 ;;
esac
mkdir "$site"
show "results/$meta/summary.json" > "$site/summary.json"
show "results/peak_mass_history_$ref/summary.json" > reference.json
stage(){
    local d=$site/$1
    ln -s "$base/runs/$2" "$d"
    grep -Fxq "$3" "$d/COMPLETE"
    (cd "$d";sha256sum --strict --status -c artifacts.sha256 full.sha256)
    sha256sum "$d"/{artifacts.sha256,inputs.sha256,full.sha256,COMPLETE} >>inputs.sha256
    echo "$1 $2" >>sources.txt
}
case "$step" in
    8) stage q "$first" "$first_marker"; stage n "$second" "$second_marker"
       sed 's/^ use_mond=.true.$/ use_mond=.false./' "$site/q/effective.nml" |cmp - "$site/n/effective.nml"
       origin=$second ;;
    160) stage q "$q" "$tag"; stage n "$n" "NEWTON_STEP160_VERIFIED $site"
         test "$site/q/output_00001" -ef "$base/runs/$first/output_00001"
         origin=$n; previous=8 ;;
    320)
         if [[ $site == l_PP ]];then
             git -C "$repo" show "$rev:provenance/tools/peak_q320_stage.sh" >peak_q320_stage.sh
             source ./peak_q320_stage.sh "${5:-1789313}" "0" q
             q320=$route_dir
         else
             source <(git -C "$repo" show "$rev:provenance/tools/peak_qpp_320_source.sh") "${5:-original}" q
             q320=$q_run
         fi
         stage q "$q320" "$tag320"; stage n "$n320" "NEWTON_STEP320_VERIFIED $site"
         if [[ $site == q_PP ]];then test "$site/q/output_00002" -ef "$base/runs/$q/output_00002";fi
         test "$site/n/output_00001" -ef "$base/runs/$n/output_00001"
         origin=$n; previous=160 ;;
    *) exit 2 ;;
esac
if [[ $step != 8 ]];then
    [[ $4 =~ ^[0-9]+$ ]]
    prior=$base/analysis/peak_compression_mass_$4
    (cd "$prior";grep -Fxq "GAS_EXCESS_MEASURED $site $previous" COMPLETE
     if ! cmp -s peak_compression_mass.py "$out/peak_compression_mass.py";then
         # The old 8/160 script differs only by the endpoint lookup.
         cmp peak_compression_mass.py <(sed -e '/^    from peak_density_growth import snapshot_number$/d' \
             -e '/^    num = snapshot_number(site, m, step, num)$/d' "$out/peak_compression_mass.py")
     fi
     sha256sum --strict --status -c artifacts.sha256)
    sha256sum "$prior"/{summary.json,artifacts.sha256} >>inputs.sha256
    cp "$prior/summary.json" prior.json
fi
grep -Fxq ' use_mond=.true.' "$site/q/effective.nml"
grep -Fxq ' use_mond=.false.' "$site/n/effective.nml"
cmp "$site/q/ramses_final3d" "$site/n/ramses_final3d"
cmp "$site/q/ramses_final3d" "$base/runs/$first/ramses_final3d"
test "$(grep -c '  ic[0-9]' "$base/runs/$first/inputs.sha256")" = 70
cmp <(grep '  ic[0-9]' "$base/runs/$first/inputs.sha256"|sort) <(grep '  ic[0-9]' "$base/runs/$origin/inputs.sha256"|sort)
for m in q n;do
    (cd "$site/$m";grep '  ic[0-9]' "$base/runs/$first/inputs.sha256"|sha256sum --strict --status -c -)
done
sha256sum job.sbatch *.py *.json revision.txt sources.txt "$site/summary.json" >> inputs.sha256
if [[ -f qpp_route.sha256 ]]; then sha256sum --strict --status -c qpp_route.sha256; sha256sum qpp_route.sha256 >>inputs.sha256; fi
/home/kjhan/miniconda3/bin/python -sB peak_compression_mass.py "$site" "$step" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch inputs.sha256 revision.txt sources.txt summary.json >artifacts.sha256
echo "GAS_EXCESS_MEASURED $site $step" >COMPLETE
