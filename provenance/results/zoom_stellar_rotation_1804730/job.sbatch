#!/bin/bash
#SBATCH --job-name=rar-stellar-rot
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=00:10:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/zoom_stellar_rotation_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/zoom_stellar_rotation_%j.err
set -euo pipefail
umask 077
module purge
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?source revision}
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show zoom_stellar_rotation_control.sbatch)
out=$base/analysis/zoom_stellar_rotation_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'touch FAILED' ERR
echo "$rev" > revision.txt
cp "$0" job.sbatch
for tool in zoom_stellar_groups ramses_snapshot_units test_zoom_stellar_groups test_zoom_stellar_rotation; do show "$tool.py" >"$tool.py"; done
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py(){ env -u LD_LIBRARY_PATH -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB "$@"; }
py -m unittest -v test_zoom_stellar_groups test_zoom_stellar_rotation >tests.log 2>&1
for model in l q; do
    if [[ $model == l ]]; then id=1793479; else id=1793478; fi
    run=$base/runs/peak_qpp_p3_z84_${model}_$id
    grep -Fxq "QPP_P3_Z84_VERIFIED $model" "$run/COMPLETE"
    path=output_00002/data_00002.h5
    (cd "$run"; grep -F "  $path" full.sha256 | sha256sum --strict --status -c -)
    sha256sum "$run/full.sha256" "$run/output_00002/info_00002.txt" >>parents.sha256
    py zoom_stellar_groups.py "$run/$path" --link-kpc 1 --min-stars 2 --kinematics >"$model.json"
done
py -c 'import json; a,b=(json.load(open(s+".json")) for s in ("l","q")); assert abs(a["scale_factor"]-b["scale_factor"])<1e-12 and a["particle_records"]>0 and all(r["positive_mass_stars"]==r["zero_mass_stars"]==0 and r["groups"]==[] for r in (a,b))'
src=$base/runs/g434_popiii_restart_energy_experiment_1767122
path=continuous/output_00001/data_00001.h5
(cd "$src"; echo "0b28982aced668f3f641730a8cb0b2d71cfb4e5120d68b51ab21164154f2193b  $path" | sha256sum --strict -c -)
sha256sum "$src/checkpoint.sha256" "$src/continuous/output_00001/info_00001.txt" >>parents.sha256
py test_zoom_stellar_rotation.py "$src/$path" >native.json
sha256sum *.py *.json tests.log job.sbatch revision.txt parents.sha256 >artifacts.sha256
echo STELLAR_ROTATION_CONTROL_VERIFIED >COMPLETE
