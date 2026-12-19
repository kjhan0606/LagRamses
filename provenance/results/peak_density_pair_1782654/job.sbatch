#!/bin/bash
#SBATCH --job-name=rar-density-pair
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_density_pair_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_density_pair_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_density_pair.sbatch")
out=$base/analysis/peak_density_pair_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
for name in peak_density_pair peak_eint_gate peak_density_resolution peak_density_growth peak_seed_force_audit lcdm_g205_spatial_refinement_z49 qumond_peak_zoom_registration lcdm_g434_music_replay qumond_parent_spectra;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
stage(){
    ln -s "$base/runs/$2" "$1"
    echo "$1 $2" >>sources.txt
    grep -Fxq "$3" "$1/COMPLETE"
    (cd "$1";sha256sum --strict --status -c artifacts.sha256
     if [[ $1 == q* ]];then sha256sum --strict --status -c full.sha256;fi)
    sha256sum "$1"/{artifacts.sha256,inputs.sha256,COMPLETE} >>inputs.sha256
}
case "$2" in
    early)
        stage q13 peak_cut13_series_1778153 "CUT13_SERIES_VERIFIED q"
        stage q14 peak_dual_series_1776625 DUAL_SERIES_VERIFIED
        stage l13 peak_cut13_lcdm_1778200 CUT13_LCDM_EARLY_VERIFIED
        stage l14 peak_zoom_lepoch_1776871 LCDM_ZOOM_EARLY_VERIFIED ;;
    segment)
        for id in 1780238 1780239;do
            audit=$base/analysis/peak_zoom_energy_gate_$id
            (cd "$audit";grep -Fxq NO_RECORDED_PRECOOLING_NEGATIVE COMPLETE;sha256sum --strict --status -c artifacts.sha256)
            sha256sum "$audit"/{artifacts.sha256,report.json} >>inputs.sha256
        done
        stage q13 peak_cut13_series_1778781 "CUT13_EXTENDED_VERIFIED q"
        stage q14 peak_dual_segment_1777535 DUAL_L14_SEGMENT_VERIFIED
        stage l13 peak_cut13_lcdm_1779078 CUT13_LCDM_SEGMENT_VERIFIED
        stage l14 peak_zoom_lepoch_1779077 LCDM_ZOOM_SEGMENT_VERIFIED
        test "$(realpath q14/output_00001)" = "$(realpath "$base/runs/peak_dual_series_1776625/output_00001")" ;;
    *) exit 2 ;;
esac
mkdir seed
ln -s "$base/runs/peak_dual_series_1776625" seed/q
ln -s ../l14 seed/l
for m in q l;do
    (cd "${m}13";grep '  ic13/ic_deltab$' inputs.sha256|sha256sum --strict --status -c -)
    (cd "seed/$m";grep -E '  ic1[34]/ic_deltab$' inputs.sha256|sha256sum --strict --status -c -)
    cmp "${m}13/ic13/ic_deltab" "seed/$m/ic13/ic_deltab"
    sha256sum "${m}13/ic13/ic_deltab" "seed/$m/ic14/ic_deltab" >>inputs.sha256
done
git -C "$repo" show "$rev:provenance/results/peak_density_growth_1782582/summary.json" >pilot.json
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -sB peak_density_pair.py "$2" >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum *.py inputs.sha256 sources.txt job.sbatch revision.txt pilot.json summary.json >artifacts.sha256
echo DENSITY_PAIR_VERIFIED >COMPLETE
