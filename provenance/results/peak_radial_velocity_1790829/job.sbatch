#!/bin/bash
#SBATCH --job-name=rar-radial-gas
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_radial_velocity_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_radial_velocity_%j.err
set -Eeuo pipefail
module purge
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_radial_velocity.sbatch")
out=$base/analysis/peak_radial_velocity_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$mode" > mode.txt
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
for name in peak_radial_velocity peak_paired_shells ramses_snapshot_units peak_density_growth peak_seed_force_audit peak_mass_weights lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:provenance/results/peak_paired_shells_1790573/summary.json" >reference.json
sha256sum *.py reference.json job.sbatch revision.txt mode.txt >inputs.sha256
prepare(){
    local site=$1 ic=$2
    mkdir "$site"
    ln -s "$base/initial_conditions/$ic" "$site/seed"
    for f in summary.json products.sha256;do
        cmp "$site/seed/$f" <(git -C "$repo" show "$rev:provenance/results/$ic/$f")
        sha256sum "$site/seed/$f" >>inputs.sha256
    done
    cp "$site/seed/summary.json" "$site/"
    (cd "$site/seed";grep -E 'ics/level_014/ic_(deltab|velb[xyz])$' products.sha256 | sha256sum --strict --status -c -)
    sha256sum "$site"/seed/{q,l}/ics/level_014/ic_{deltab,velbx,velby,velbz} "$site/summary.json" >>inputs.sha256
}
stage(){
    local folder=$1 run=$2 marker=$3
    ln -s "$base/runs/$run" "$folder"
    grep -Fxq "$marker" "$folder/COMPLETE"
    (cd "$folder";sha256sum --strict --status -c artifacts.sha256
     if [[ -f full.sha256 ]];then sha256sum --strict --status -c full.sha256;fi)
    sha256sum "$folder"/{artifacts.sha256,inputs.sha256,COMPLETE} >>inputs.sha256
    echo "$folder $run" >>sources.txt
}
prepare q_PP peak_qpp_zoom_1790373
prepare l_PP peak_reference_zoom_1781057
stage l_PP/q peak_dual_series_1782177 REFERENCE_SERIES_VERIFIED
stage q_PP/q peak_qpp_early_q_1790529 'QPP_EARLY_VERIFIED q'
cmp q_PP/summary.json q_PP/q/site.json
if [[ $mode == qnl ]];then
    stage l_PP/n peak_dual_newton_1782256 REFERENCE_NEWTON_VERIFIED
    stage l_PP/l peak_zoom_lepoch_1782345 LCDM_REFERENCE_EARLY_VERIFIED
    stage q_PP/l peak_qpp_early_l_1790530 'QPP_EARLY_VERIFIED l'
    stage q_PP/n peak_qpp_early_n_1790597 'QPP_EARLY_VERIFIED n'
    grep -Fxq 'PAIRED_SHELLS_VERIFIED early' "$base/analysis/peak_paired_shells_1790607/COMPLETE"
    for site in l_PP q_PP;do
        cmp <(grep '  ic[0-9]' "$site/q/inputs.sha256") <(grep '  ic[0-9]' "$site/n/inputs.sha256")
        cmp <(grep '  ramses_final3d$' "$site/q/inputs.sha256") <(grep '  ramses_final3d$' "$site/n/inputs.sha256")
    done
else
    test "$mode" = q
fi
for site in l_PP q_PP;do
    for m in q l n;do
        if [[ -d $site/$m ]];then
            seed=$m
            if [[ $m == n ]];then seed=q;fi
            for name in ic_deltab ic_velbx ic_velby ic_velbz;do
                test "$site/$m/ic14/$name" -ef "$site/seed/$seed/ics/level_014/$name"
            done
        fi
    done
done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -sB peak_radial_velocity.py >summary.json
sha256sum --strict --status -c inputs.sha256
sha256sum *.py inputs.sha256 sources.txt job.sbatch revision.txt reference.json mode.txt summary.json >artifacts.sha256
echo "RADIAL_VELOCITY_VERIFIED $mode" >COMPLETE
