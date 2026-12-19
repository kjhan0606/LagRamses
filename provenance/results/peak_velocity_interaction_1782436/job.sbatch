#!/bin/bash
#SBATCH --job-name=rar-vel-interact
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=14G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_velocity_interaction_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_velocity_interaction_%j.err
set -euo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
root=$base/analysis/peak_velocity_interaction_$SLURM_JOB_ID
mkdir "$root";cd "$root"
cmp "$0" <(git -C "$repo" show "$1:provenance/tools/peak_velocity_interaction.sbatch")
cp "$0" job.sbatch
echo "$1" > revision.txt
echo "$2" > mode.txt
for p in peak_velocity_interaction peak_zoom_curl ramses_snapshot_units lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$1:provenance/tools/$p.py" > "$p.py"
done
git -C "$repo" show "$1:provenance/results/peak_pilot_l14_1775743/summary.json" > target.json
stage(){
    ln -s "$base/runs/$2" "$1"
    grep -Fxq "$3" "$1/COMPLETE"
    (cd "$1";sha256sum --strict --status -c artifacts.sha256
     if [[ $1 != l ]];then sha256sum --strict --status -c full.sha256;fi)
    echo "$1 $2" >> sources.txt
    sha256sum "$1"/{artifacts.sha256,effective.nml,output_00001/info_00001.txt} >> inputs.sha256
}
case "$2" in
pilot)
    stage q peak_dual_series_1776625 DUAL_SERIES_VERIFIED
    stage n peak_dual_newton_1777551 DUAL_NEWTON_VERIFIED
    stage l peak_zoom_lepoch_1776871 LCDM_ZOOM_EARLY_VERIFIED
    git -C "$repo" show "$1:provenance/results/peak_seed_segments_1782371/summary.json" > pilot.json ;;
calibrated)
    [[ $3 =~ ^[0-9]+$ && $4 =~ ^[0-9]+$ ]]
    stage q peak_dual_series_1782177 REFERENCE_SERIES_VERIFIED
    stage n peak_dual_newton_1782256 REFERENCE_NEWTON_VERIFIED
    stage l peak_zoom_lepoch_1782345 LCDM_REFERENCE_EARLY_VERIFIED
    stage qs "astra_velocity_q_$3" 'SWAPPED_VELOCITY_VERIFIED q'
    stage ns "astra_velocity_n_$4" 'SWAPPED_VELOCITY_VERIFIED n'
    for branch in q n;do
        cmp "$branch/effective.nml" "${branch}s/effective.nml"
        cmp "$branch/ramses_final3d" "${branch}s/ramses_final3d"
    done
    for d in ic{8..14};do
        test "$(realpath qs/$d)" = "$(realpath ns/$d)"
        test "$(realpath qs/$d)" = "$(realpath "$base/analysis/astra_velocity_prepare_1782422/$d")"
        for f in ic_deltab ic_refmap ic_pvar_00014;do cmp "q/$d/$f" "qs/$d/$f";done
    done ;;
*) exit 2 ;;
esac
cmp q/ramses_final3d n/ramses_final3d
sed 's/^ use_mond=.true.$/ use_mond=.false./' q/effective.nml | cmp - n/effective.nml
for d in ic{8..14};do test "$(realpath q/$d)" = "$(realpath n/$d)";done
sha256sum *.py *.json sources.txt >> inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/home/kjhan/miniconda3/bin/python -sB peak_velocity_interaction.py "$2" > summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 sources.txt job.sbatch revision.txt mode.txt summary.json > artifacts.sha256
echo "VELOCITY_INTERACTION_VERIFIED $2" > COMPLETE
