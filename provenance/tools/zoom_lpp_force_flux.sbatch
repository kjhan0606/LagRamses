#!/bin/bash
#SBATCH --job-name=rar-lpp-force-flux
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lpp_force_flux_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lpp_force_flux_%j.err
set -Eeuo pipefail
umask 077
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mkdir "$base/analysis/lpp_force_flux_$SLURM_JOB_ID"
cd "$base/analysis/lpp_force_flux_$SLURM_JOB_ID"
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/zoom_lpp_force_flux.sbatch")
echo "$rev" >revision.txt
for s in zoom_lpp_force_flux zoom_force_flux zoom_initial_flux zoom_trace_growth lcdm_g434_trace_density lcdm_g205_spatial_refinement_z49; do
    git -C "$repo" show "$rev:provenance/tools/$s.py" >"$s.py"
done
git -C "$repo" show "$rev:provenance/results/peak_reference_zoom_1781057/summary.json" >site.json
seed=$base/initial_conditions/peak_reference_zoom_1781057
cmp "$seed/summary.json" site.json
for step in 8 160; do
    case "$step" in
    8) n=peak_dual_newton_1782256; q=peak_dual_series_1782177; out=00001
       nh=c54209c1960416e817f2a410bc0486a90764a5b6263328677961f1cc878d6f26
       qh=4960f62dc9862cc4421220cf67eae0fbbc9eeb193dfc3100bd39d6b7791c8557 ;;
    160) n=peak_n160_1790673; q=peak_calibrated_segment_1789254; out=00002
       nh=f20f686afbb7188464d9a3b8167a8696e765d9df0085a68a2b6905a195e74dff
       qh=b8f2c52afce9cecc4378db119d1dfff341d0a2e26555c3c86ccc481df8c65fbe ;;
    esac
    n=$base/runs/$n; q=$base/runs/$q
    test -s "$n/COMPLETE" && test -s "$q/COMPLETE"
    echo "$nh  $n/output_00001/data_00001.h5" >>snapshots.sha256
    echo "$qh  $q/output_$out/data_$out.h5" >>snapshots.sha256
    cmp "$n/ramses_final3d" "$q/ramses_final3d"
    grep -Fxq ' use_mond=.false.' "$n/effective.nml"
    grep -Fxq ' use_mond=.true.' "$q/effective.nml"
    cmp <(grep -vE '^ (use_mond|nrestart|informat)=' "$n/effective.nml") <(grep -vE '^ (use_mond|nrestart|informat)=' "$q/effective.nml")
    for lvl in {8..14}; do
        for field in ic_{deltab,velbx,velby,velbz,refmap}; do
            [[ "$n/ic$lvl/$field" -ef "$q/ic$lvl/$field" ]]
        done
    done
    git -C "$repo" show "$rev:provenance/results/zoom_force_flux_1803757/step_$step.json" >"first_site_$step.json"
    sha256sum "$n"/{effective.nml,ramses_final3d} "$q/effective.nml" "$n"/ic14/ic_{deltab,refmap,velbx,velby,velbz} "$q/output_$out/info_$out.txt" >>inputs.sha256
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB zoom_lpp_force_flux.py "$n" "$q" "$step" "$out" >"step_$step.json"
done
sha256sum --strict --status -c snapshots.sha256 inputs.sha256
sha256sum job.sbatch revision.txt *.py site.json inputs.sha256 snapshots.sha256 first_site_*.json step_*.json sites_*.csv >artifacts.sha256
echo LPP_FORCE_FLUX_VERIFIED >COMPLETE
