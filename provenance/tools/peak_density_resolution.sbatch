#!/bin/bash
#SBATCH --job-name=rar-density-res
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_density_resolution_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_density_resolution_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_density_resolution.sbatch")
out=$base/analysis/peak_density_resolution_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
mode=$2
for name in peak_density_resolution peak_density_growth peak_seed_force_audit lcdm_g205_spatial_refinement_z49 qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:provenance/results/peak_density_growth_1782582/summary.json" >pilot.json
stage(){
    ln -s "$base/runs/$2" "$1"
    echo "$1 $2" >>sources.txt
    grep -Fxq "$3" "$1/COMPLETE"
    (cd "$1";sha256sum --strict --status -c artifacts.sha256 full.sha256)
    sha256sum "$1"/{artifacts.sha256,full.sha256,inputs.sha256} >>inputs.sha256
    cmp q13/ramses_final3d "$1/ramses_final3d"
}
stage q13 peak_cut13_series_1778153 "CUT13_SERIES_VERIFIED q"
stage q13long peak_cut13_series_1778781 "CUT13_EXTENDED_VERIFIED q"
stage n13long peak_cut13_series_1778798 "CUT13_EXTENDED_VERIFIED n"
stage q14 peak_dual_series_1776625 DUAL_SERIES_VERIFIED
case "$mode" in
    pilot)
        stage n13 peak_cut13_series_1778154 "CUT13_SERIES_VERIFIED n"
        stage n14 peak_dual_newton_1777551 DUAL_NEWTON_VERIFIED ;;
    segment)
        stage q14long peak_dual_segment_1777535 DUAL_L14_SEGMENT_VERIFIED
        stage n14long peak_dual_newton_1778799 DUAL_NEWTON_EXTENDED_VERIFIED
        test "$(realpath q14long/output_00001)" = "$(realpath q14/output_00001)" ;;
    *) exit 2 ;;
esac
mkdir seed
ln -s ../q14 seed/q
for m in q13 q14;do
    (cd "$m";grep -E '  ic[0-9]' inputs.sha256 |sha256sum --strict --status -c -)
done
for d in q13long n13long n13 n14 n14long q14;do
    if [[ -d "$d" ]];then
        cmp <(grep -E '  ic[0-9]' q13/inputs.sha256) <(grep -E '  ic[0-9]' "$d/inputs.sha256"|grep -v '  ic14/')
    fi
done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -sB peak_density_resolution.py "$mode" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum *.py inputs.sha256 sources.txt job.sbatch revision.txt pilot.json summary.json >artifacts.sha256
echo DENSITY_RESOLUTION_VERIFIED >COMPLETE
