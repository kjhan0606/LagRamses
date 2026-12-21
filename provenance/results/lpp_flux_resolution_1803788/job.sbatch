#!/bin/bash
#SBATCH --job-name=rar-lpp-flux-res
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=3G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/lpp_flux_res_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/lpp_flux_res_%j.err
set -Eeuo pipefail
umask 077
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mkdir "$base/analysis/lpp_flux_resolution_$SLURM_JOB_ID"
cd "$base/analysis/lpp_flux_resolution_$SLURM_JOB_ID"
cp "$0" job.sbatch
cmp job.sbatch <(git -C "$repo" show "$rev:provenance/tools/zoom_lpp_flux_resolution.sbatch")
echo "$rev" >revision.txt
for s in zoom_lpp_force_flux zoom_force_flux zoom_initial_flux zoom_trace_growth lcdm_g434_trace_density lcdm_g205_spatial_refinement_z49; do
    git -C "$repo" show "$rev:provenance/tools/$s.py" >"$s.py"
done
seed=$base/initial_conditions/peak_pilot_l14_1775743
git -C "$repo" show "$rev:provenance/results/peak_pilot_l14_1775743/summary.json" >site.json
cmp "$seed/summary.json" site.json
git -C "$repo" show "$rev:provenance/results/zoom_force_flux_1803757/step_160.json" >first_site_160.json
for level in 13 14; do
  if [[ $level == 13 ]]; then
    q=peak_cut13_series_1778781; n=peak_cut13_series_1778798; out=00001
    qh=0ac4a7f78b53673848fe58b303627714185e013a87bfd612894d9d02537d21d1
    nh=db2195ec048ce2d3477858f3eb6680a165fee1ff2be229f4effbe1e93316342c
  else
    q=peak_dual_segment_1777535; n=peak_dual_newton_1778799; out=00002
    qh=85464cd04f9c80502d304e7b52f3698af394d8e1a46c05cc4ad85e426c9161f7
    nh=b353a1e5b1bb55d4917f37eee3ea14df96939deb542053866e78b06f9f39ebdf
  fi
  q=$base/runs/$q; n=$base/runs/$n
  test -s "$q/COMPLETE"; test -s "$n/COMPLETE"
  grep -Fxq ' use_mond=.true.' "$q/effective.nml"
  grep -Fxq ' use_mond=.false.' "$n/effective.nml"
  grep -Fxq " levelmax=$level" "$q/effective.nml"
  cmp <(grep -vE '^ (use_mond|nrestart|informat)=' "$q/effective.nml") <(grep -vE '^ (use_mond|nrestart|informat)=' "$n/effective.nml")
  cmp "$q/ramses_final3d" "$n/ramses_final3d"
  cmp "$q/ramses_final3d" "$base/runs/peak_cut13_series_1778781/ramses_final3d"
  for ((lvl=8;lvl<=level;lvl++));do
    for field in ic_{deltab,velbx,velby,velbz}; do
      [[ "$n/ic$lvl/$field" -ef "$q/ic$lvl/$field" ]]
      printf -v lev '%03d' "$lvl"
      [[ "$n/ic$lvl/$field" -ef "$seed/q/ics/level_$lev/$field" ]]
    done
    [[ "$q/ic$lvl/ic_refmap" -ef "$n/ic$lvl/ic_refmap" ]]
  done
  echo "$nh  $n/output_00001/data_00001.h5" >> snapshots.sha256
  echo "$qh  $q/output_$out/data_$out.h5" >> snapshots.sha256
  sha256sum "$q/ramses_final3d" "$q/effective.nml" "$n/effective.nml" "$q/output_$out/info_$out.txt" "$n/ic$level"/ic_{deltab,refmap,velbx,velby,velbz} >>inputs.sha256
  env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONOPTIMIZE /home/kjhan/miniconda3/bin/python -sB zoom_lpp_force_flux.py "$n" "$q" 160 "$out" "$level" >"level_$level.json"
  mv sites_160.csv "cells_$level.csv"
done
sha256sum --strict --status -c snapshots.sha256 inputs.sha256
sha256sum job.sbatch revision.txt *.py site.json inputs.sha256 snapshots.sha256 first_site_160.json level_*.json cells_*.csv >artifacts.sha256
echo LPP_FLUX_RESOLUTION_VERIFIED >COMPLETE
