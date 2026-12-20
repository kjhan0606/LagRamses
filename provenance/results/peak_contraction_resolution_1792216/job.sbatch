#!/bin/bash
#SBATCH --job-name=rar-shell-res
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_shell_resolution_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_shell_resolution_%j.err
set -Eeuo pipefail
module purge
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
task=${2:-shell}
case "$task" in
    shell) program=peak_shell_resolution; marker=SHELL_RESOLUTION_VERIFIED ;;
    contraction) program=peak_contraction_resolution; marker=CONTRACTION_PILOT_MEASURED ;;
    history) program=peak_gap_history; marker=GAP_HISTORY_VERIFIED ;;
    *) exit 2 ;;
esac
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_shell_resolution.sbatch")
out=$base/analysis/${program}_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
for name in "$program" peak_paired_shells peak_mass_weights peak_eint_gate peak_density_resolution peak_density_growth peak_seed_force_audit lcdm_g205_spatial_refinement_z49 qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
if [[ $task == contraction ]];then
    for name in peak_shell_contraction peak_radial_velocity ramses_snapshot_units;do
        git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
    done
    git -C "$repo" show "$rev:provenance/results/peak_shell_resolution_1790617/summary.json" >shells.json
elif [[ $task == history ]];then
    git -C "$repo" show "$rev:provenance/results/peak_density_pair_1782648/summary.json" >early.json
    git -C "$repo" show "$rev:provenance/results/peak_density_pair_1782654/summary.json" >late.json
    git -C "$repo" show "$rev:provenance/results/peak_contrast_terms_1790689/summary.json" >terms.json
else
    git -C "$repo" show "$rev:provenance/results/peak_density_growth_1782582/summary.json" >pilot.json
    git -C "$repo" show "$rev:provenance/results/peak_paired_shells_1790573/summary.json" >calibrated.json
fi
sha256sum *.py job.sbatch revision.txt *.json >inputs.sha256
stage(){
    local folder=$1 run=$2 marker=$3
    ln -s "$base/runs/$run" "$folder"
    grep -Fxq "$marker" "$folder/COMPLETE"
    (cd "$folder";sha256sum --strict --status -c artifacts.sha256
     if [[ $folder != l* ]];then sha256sum --strict --status -c full.sha256;fi)
    sha256sum "$folder"/{artifacts.sha256,inputs.sha256,COMPLETE} >>inputs.sha256
    echo "$folder $run" >>sources.txt
}
stage q13 peak_cut13_series_1778153 "CUT13_SERIES_VERIFIED q"
stage n13 peak_cut13_series_1778154 "CUT13_SERIES_VERIFIED n"
stage q13half peak_cut13_series_1782634 "CUT13_HALF_VERIFIED q"
stage n13half peak_cut13_series_1782635 "CUT13_HALF_VERIFIED n"
stage q13long peak_cut13_series_1778781 "CUT13_EXTENDED_VERIFIED q"
stage n13long peak_cut13_series_1778798 "CUT13_EXTENDED_VERIFIED n"
stage q14 peak_dual_series_1776625 DUAL_SERIES_VERIFIED
stage n14 peak_dual_newton_1777551 DUAL_NEWTON_VERIFIED
stage q14long peak_dual_segment_1777535 DUAL_L14_SEGMENT_VERIFIED
stage n14long peak_dual_newton_1778799 DUAL_NEWTON_EXTENDED_VERIFIED
stage l13 peak_cut13_lcdm_1778200 CUT13_LCDM_EARLY_VERIFIED
stage l14 peak_zoom_lepoch_1776871 LCDM_ZOOM_EARLY_VERIFIED
stage l13long peak_cut13_lcdm_1779078 CUT13_LCDM_SEGMENT_VERIFIED
stage l14long peak_zoom_lepoch_1779077 LCDM_ZOOM_SEGMENT_VERIFIED
test q14long/output_00001 -ef q14/output_00001
for folder in q13 n13 q13half n13half q13long n13long q14 n14 q14long n14long;do
    cmp q13/ramses_final3d "$folder/ramses_final3d"
    if [[ $folder != q14long ]];then
        cmp <(grep -E '  ic[0-9]' q13/inputs.sha256) <(grep -E '  ic[0-9]' "$folder/inputs.sha256"|grep -v '  ic14/')
    fi
done
for folder in n14 n14long;do
    cmp <(grep -E '  ic[0-9]' q14/inputs.sha256) <(grep -E '  ic[0-9]' "$folder/inputs.sha256")
done
mkdir seed
for m in q l;do
    ln -s "../${m}14" "seed/$m"
    (cd "${m}13";grep '  ic13/ic_deltab$' inputs.sha256|sha256sum --strict --status -c -)
    (cd "${m}14";grep -E '  ic1[34]/ic_deltab$' inputs.sha256|sha256sum --strict --status -c -)
    cmp "${m}13/ic13/ic_deltab" "${m}14/ic13/ic_deltab"
    sha256sum "${m}13/ic13/ic_deltab" "${m}14/ic14/ic_deltab" >>inputs.sha256
done
for m in q n;do
    sed -e 's/^ nstepmax=9$/ nstepmax=17/' -e 's/^ foutput=8$/ foutput=16/' "${m}13/effective.nml" | cmp - "${m}13half/effective.nml"
done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -sB "$program.py" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 sources.txt job.sbatch revision.txt summary.json >artifacts.sha256
echo "$marker" >COMPLETE
