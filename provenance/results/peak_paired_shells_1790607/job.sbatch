#!/bin/bash
#SBATCH --job-name=rar-pair-shells
#SBATCH --no-requeue
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_paired_shells_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_paired_shells_%j.err
set -Eeuo pipefail
module purge
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=$2
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_paired_shells.sbatch")
out=$base/analysis/peak_paired_shells_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
printf '%s\n' "$mode" > mode.txt
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
for name in peak_paired_shells peak_density_growth peak_seed_force_audit peak_mass_weights lcdm_g205_spatial_refinement_z49;do
    git -C "$repo" show "$rev:provenance/tools/$name.py" > "$name.py"
done
git -C "$repo" show "$rev:provenance/results/peak_density_growth_1782601/summary.json" >reference.json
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
    (cd "$site/seed";grep 'ics/level_014/ic_deltab$' products.sha256 | sha256sum --strict --status -c -)
    sha256sum "$site"/seed/{q,l}/ics/level_014/ic_deltab "$site/summary.json" >>inputs.sha256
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
case "$mode" in
    reference)
        prepare l_PP peak_reference_zoom_1781057
        stage l_PP/q peak_dual_series_1782177 REFERENCE_SERIES_VERIFIED
        stage l_PP/n peak_dual_newton_1782256 REFERENCE_NEWTON_VERIFIED
        stage l_PP/l peak_zoom_lepoch_1782345 LCDM_REFERENCE_EARLY_VERIFIED
        stage l_PP/seq peak_sequential_calibrated_series_1782687 CALIBRATED_SEQUENTIAL_START_VERIFIED
        cmp <(grep '  ic[0-9]' l_PP/q/inputs.sha256) <(grep '  ic[0-9]' l_PP/n/inputs.sha256)
        cmp <(grep '  ramses_final3d$' l_PP/q/inputs.sha256) <(grep '  ramses_final3d$' l_PP/n/inputs.sha256)
        for m in q l;do
            mkdir "q_PP/$m"
            ln -s "$PWD/q_PP/seed/$m/ics/level_014" "q_PP/$m/ic14"
        done ;;
    early)
        stage q_PP/q peak_qpp_early_q_1790529 'QPP_EARLY_VERIFIED q'
        stage q_PP/l peak_qpp_early_l_1790530 'QPP_EARLY_VERIFIED l'
        stage q_PP/n peak_qpp_early_n_1790597 'QPP_EARLY_VERIFIED n'
        grep -Fxq a46255937056eefe02a3026010538e2385d858c3 q_PP/n/revision.txt
        grep -Fxq 5a141a311a4a8621474941bea49ddac3d6a94ed8 q_PP/q/revision.txt
        for m in q l n;do
            cmp q_PP/summary.json "q_PP/$m/site.json"
            (cd "q_PP/$m";sha256sum --strict --status -c inputs.sha256)
        done
        test "$(grep -c '  ic[0-9]' q_PP/q/inputs.sha256)" = 70
        cmp <(grep -E '  (ic[0-9]|ssp/|ramses_final3d$)' q_PP/q/inputs.sha256) \
            <(grep -E '  (ic[0-9]|ssp/|ramses_final3d$)' q_PP/n/inputs.sha256)
        sed 's/^ use_mond=\.true\.$/ use_mond=.false./' q_PP/q/effective.nml | cmp - q_PP/n/effective.nml
        grep -Fxq ' use_mond=.false.' q_PP/n/effective.nml
        git -C "$repo" show "$rev:provenance/results/peak_paired_shells_1790573/summary.json" > first.json
        sha256sum first.json >>inputs.sha256 ;;
    *) exit 2 ;;
esac
for site in *_PP;do
    for m in q l;do
        test "$site/$m/ic14/ic_deltab" -ef "$site/seed/$m/ics/level_014/ic_deltab"
    done
done
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH LD_LIBRARY_PATH
/home/kjhan/miniconda3/bin/python -sB peak_paired_shells.py >summary.json
extras=()
if [[ $mode == early ]];then
    /home/kjhan/miniconda3/bin/python -IsB - <<'PY'
import json, math
from pathlib import Path
first=json.loads(Path('first.json').read_text())
second=json.loads(Path('summary.json').read_text())['q_PP']
assert second["centre_l14"]==first["q_PP"]["centre_l14"]
out=[]
for site,result in (("l_PP",first["l_PP"]),("q_PP",second)):
    for k in ("4","8","16","32"):
        row=result["radii"][k]
        f,c=row["fine"],row["coarse"]
        if site=="q_PP":
            for name in ("q_ic","l_ic"):
                assert f[name]==first[site]["radii"][k]["fine"][name]
        d=f["gravity_difference"]
        assert math.isclose(d,f["q"]["change"]-f["n"]["change"],rel_tol=1.e-10,abs_tol=1.e-19)
        out.append(dict(site=site,radius_kpc_h=row["comoving_kpc_h"],
                        initial_excess=f["q_ic"]["excess"],q_minus_n=d,
                        relative_to_initial=d/f["q_ic"]["excess"],
                        quadrature_shift=d-c["gravity_difference"],
                        lcdm_change=f["l"]["change"],q_change=f["q"]["change"],
                        newton_change=f["n"]["change"]))
Path("comparison.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
PY
    extras=(comparison.json first.json)
fi
sha256sum --strict --status -c inputs.sha256
sha256sum *.py inputs.sha256 sources.txt job.sbatch revision.txt reference.json mode.txt summary.json "${extras[@]}" >artifacts.sha256
echo "PAIRED_SHELLS_VERIFIED $mode" >COMPLETE
