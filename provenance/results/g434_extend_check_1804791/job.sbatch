#!/bin/bash
#SBATCH --job-name=rar-g434-extend-test
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_extend_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_extend_check_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONOPTIMIZE PYTHONPATH PYTHONHOME
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?source revision}
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g434_extension_check.sbatch)
out=$base/analysis/g434_extend_check_${SLURM_JOB_ID:?}
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
for s in zoom_paired_ages ramses_snapshot_units zoom_epoch peak_qpp_p3_epoch; do show "provenance/tools/$s.py" >"$s.py"; done
for s in check_qumond_cosmo_step check_grafic_zoom_reader; do show "tests/$s.py" >"$s.py"; done
cmp <(show provenance/tools/g451_resume.sbatch) <(git -C "$repo" show 40fb84fd:provenance/tools/g451_resume.sbatch)
cmp <(show provenance/tools/zoom_hydro_runtime.sh) <(git -C "$repo" show 10101d3a:provenance/tools/zoom_hydro_runtime.sh)
py=/home/kjhan/miniconda3/bin/python
previous=$base/analysis/zoom_extend_control_1804754
(cd "$previous" && sha256sum --strict --status -c artifacts.sha256)
control=$base/analysis/zoom_epoch_control_1801898
(cd "$control" && sha256sum --strict --status -c artifacts.sha256)
sha256sum "$previous/artifacts.sha256" "$control/artifacts.sha256" >parents.sha256
for m in q l; do
    if [[ $m == q ]]; then
        first=1802014; other=1801737; orig=1793174; z84=1793478; nml=qumond; args=()
    else
        first=1802013; other=1801736; orig=1793175; z84=1793479; nml=lcdm; args=(--partner "$control/q.json")
    fi
    a=$base/runs/g434_first_${m}_$first
    b=$base/runs/g451_first_${m}_$other
    stage=$base/initial_conditions/g434_reader_inputs_1802011
    for run in "$a" "$b"; do
        (cd "$run" && sha256sum --strict --status -c artifacts.sha256 inputs.sha256 logs.sha256)
        sha256sum "$run/artifacts.sha256" >>parents.sha256
    done
    grep -Fxq "G434_INITIAL_STEP_VERIFIED $m" "$a/COMPLETE"
    grep -Fxq "G451_INITIAL_STEP_VERIFIED $m" "$b/COMPLETE"
    cmp "$a/effective.nml" "$stage/$nml.nml"
    cmp "$a/ramses_final3d" "$b/ramses_final3d"
    cmp <(sed '/^!/d' "$a/effective.nml") <(sed '/^!/d' "$b/effective.nml")
    for i in {8..12}; do [[ "$a/ic$i" -ef "$stage/$m/ic$i" && ! "$a/ic$i" -ef "$b/ic$i" ]]; done
    mkdir "$m"; cd "$m"
    cp "$a/summary.json" initial.json
    cp "$base/analysis/zoom_first_mass_1801833/$m.json" control.json
    cp "$a/effective.nml" effective.nml
    "$py" -sB ../zoom_epoch.py prepare "$m" "$base/runs/peak_qpp_p3_epoch_${m}_$orig/output_00001/data_00001.h5" "${args[@]}" >estimate.json
    cd ..
    cp "$base/runs/peak_qpp_p3_z84_${m}_$z84/output_00002/info_00002.txt" "$m/control_info.txt"
done
"$py" -sB zoom_paired_ages.py --q q/control_info.txt "$control/q.json" --l l/control_info.txt "$control/l.json" >control_ages.json
"$py" -sB - <<'PY' >planned_ages.json
from zoom_paired_ages import elapsed_myr,read_info
from pathlib import Path
import json
x=json.load(open('/gpfs/kjhan/RAR_QUMOND/analysis/zoom_extend_control_1804754/result.json'))
out={}
for n,a in x['cap_saturated_scale_factors'].items():
    out[n]={}
    for m in 'lq':
        h=read_info(Path(m)/'control_info.txt')
        out[n][m]=elapsed_myr(a,h['H0'],h['omega_m'],h['omega_l'],h['omega_k'])
print(json.dumps(out,indent=2))
PY
sha256sum *.py *.json job.sbatch revision.txt parents.sha256 {l,q}/{estimate.json,effective.nml,control_info.txt,initial.json,control.json} >artifacts.sha256
sha256sum --strict --status -c artifacts.sha256
echo G434_EXTENSION_INPUTS_VERIFIED >COMPLETE
