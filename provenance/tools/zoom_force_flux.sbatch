#!/bin/bash
#SBATCH --job-name=rar-force-flux
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_force_flux_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_force_flux_%j.err
set -Eeuo pipefail
umask 077
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mkdir "$base/analysis/zoom_force_flux_$SLURM_JOB_ID"
cd "$base/analysis/zoom_force_flux_$SLURM_JOB_ID"
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/zoom_force_flux.sbatch")
echo "$rev" >revision.txt
for s in zoom_force_flux zoom_trace_growth lcdm_g434_trace_density lcdm_g205_spatial_refinement_z49; do
    git -C "$repo" show "$rev:provenance/tools/$s.py" >"$s.py"
done
source_dir="$base/analysis/zoom_initial_flux_1803697"
(cd "$source_dir"; cmp artifacts.sha256 <(git -C "$repo" show "$rev:provenance/results/zoom_initial_flux_1803697/artifacts.sha256")
 sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
for step in 8 160; do
    case "$step" in
    8) n=peak_qpp_early_n_1790597; q=peak_qpp_early_q_1790529; out=00001; sample=control_1802154
       nh=2407b9442d7d5c6d4d31b4c585662e6cbf75aecbacd4d13891021a1a9822b95b
       qh=547081b6f7905fcf03c8b2ec9d45fd8087f80c9843721f8a4fea9ed8184ee5a7 ;;
    160) n=peak_n160_1790674; q=peak_qpp_segment_1790641; out=00002; sample=control_z84_1802202
       nh=7272aa85f26e09d97dc0f45bb3078b8d716803f889d8f4645af1c8cad282c347
       qh=8259698167315966e4ad5f7178e02d45c1af8517013e2c7b7598b71ad39cb691 ;;
    esac
    n=$base/runs/$n; q=$base/runs/$q
    echo "$nh  $n/output_00001/data_00001.h5" >>snapshots.sha256
    echo "$qh  $q/output_$out/data_$out.h5" >>snapshots.sha256
    cmp "$n/ramses_final3d" "$q/ramses_final3d"
    grep -Fxq ' use_mond=.false.' "$n/effective.nml"
    grep -Fxq ' use_mond=.true.' "$q/effective.nml"
    cmp <(grep -vE '^ (use_mond|nrestart|informat)=' "$n/effective.nml") <(grep -vE '^ (use_mond|nrestart|informat)=' "$q/effective.nml")
    initial=$base/analysis/zoom_trace_growth_$sample
    for lvl in {8..14}; do
      for field in ic_{refmap,deltab,velbx,velby,velbz}; do
        [[ "$n/ic$lvl/$field" -ef "$q/ic$lvl/$field" && "$q/ic$lvl/$field" -ef "$initial/q/ic$lvl/$field" ]]
      done
    done
    sha256sum "$n"/{effective.nml,ramses_final3d} "$q/effective.nml" "$initial/growth.json" "$source_dir/flux_$out.csv" >>inputs.sha256
    env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB zoom_force_flux.py "$n" "$q" "$initial/growth.json" "$source_dir/flux_$out.csv" "$step" "$out" >"step_$step.json"
done
sha256sum --strict --status -c snapshots.sha256 inputs.sha256
sha256sum job.sbatch revision.txt *.py inputs.sha256 snapshots.sha256 step_*.json sites_*.csv >artifacts.sha256
echo FORCE_FLUX_VERIFIED > COMPLETE
