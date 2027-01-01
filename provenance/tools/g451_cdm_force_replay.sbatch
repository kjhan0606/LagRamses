#!/bin/bash
#SBATCH --job-name=rar-g451-cdm-force
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=12G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_cdm_force_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_cdm_force_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_cdm_force_replay.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
src=$base/analysis/g451_pair_update_1890162
(cd "$src"
 test ! -e FAILED
 grep -Fxq 'G451_PAIR_VERIFIED step621' COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
out=$base/analysis/g451_cdm_force_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$src"/{snapshots.txt,report.json,measurements.json} .
sha256sum "$src"/{artifacts.sha256,COMPLETE,snapshots.txt,report.json,measurements.json} >parents.sha256
read -r stage l q extra <snapshots.txt
[[ $stage == step621 && -z $extra ]]
check_snapshot(){
    local model=$1 snapshot=$2 job=$3
    local run=$base/runs/g451_step621_"$model"_$job
    [[ $snapshot == "$run/output_00004/data_00004.h5" && -f $snapshot && ! -L $snapshot ]]
    (cd "$run"
     grep -Fxq "G451_STEP621_VERIFIED $model" COMPLETE
     grep -Fq '  output_00004/data_00004.h5' checkpoint.sha256
     sha256sum --strict --status -c checkpoint.sha256)
}
check_snapshot l "$l" 1804836 &
lcdm_check=$!
check_snapshot q "$q" 1804835 &
qumond_check=$!
wait "$lcdm_check"
wait "$qumond_check"
for snapshot in "$l" "$q"; do
    run=$(dirname "$(dirname "$snapshot")")
    sha256sum "$run"/{COMPLETE,checkpoint.sha256} >>parents.sha256
done
for name in g451_rar g451_equal_acceleration test_g451_rar test_g451_equal_acceleration \
    rar_zoom_source rar_zoom_ring_forces analyze_qumond_spherical_reference \
    rar_zoom_matched_rar rar_zoom_force_convergence rar_zoom_gas_rotation lcdm_g205_spatial_refinement_z49 \
    ramses_snapshot_units ngc2403_radial_contrast zoom_stellar_groups; do
    show "$name.py" >"$name.py"
done
python=/home/kjhan/miniconda3/bin/python
"$python" -sB -m unittest test_g451_rar test_g451_equal_acceleration >validation.txt 2>&1
"$python" -sB - "$l" "$q" <<'PY' >cdm_force.json
import json
from pathlib import Path
import sys

import numpy as np

from g451_rar import MESHES
from rar_zoom_ring_forces import measure

radii = [1., 2., 4., 8.]
report = json.loads(Path("report.json").read_text())
assert report["stage"] == "step621" and report["scope"] == "pair"
state = report["models"]
assert state["l"]["active_stars"] == state["q"]["active_stars"] == 0
np.testing.assert_allclose(state["l"]["aexp"], state["q"]["aexp"], rtol=1.e-11)
frames = json.loads(Path("measurements.json").read_text())["centre_rings"]
models = {}
for model, snapshot in zip(("l", "q"), sys.argv[1:3], strict=True):
    frame = frames[model]["profiles"][frames[model]["selections"]["tag"]]
    old = {r["r_kpc"]: r["inward_m_s2"] for r in frame["rings"]}
    windows = {}
    for name, grid in zip(MESHES, ((11, 128), (12, 256), (11, 256)), strict=True):
        print(f"{model} {name}", file=sys.stderr, flush=True)
        data = measure(Path(snapshot), radii, [0.], frame["xyz_box"], frame["j_kpc_kms"], 64,
                       baryon_grid=grid, baryon_anchor_level=8, fixed_source_qumond=True,
                       fixed_source_cdm=(model == "l"))
        np.testing.assert_allclose(data["scale_factor"], state[model]["aexp"], rtol=1.e-11)
        mass = data["baryon_source"]["mass_msun"]
        assert (mass["cdm"] > 0) == (model == "l")
        assert mass["stars"] == mass["black_holes"] == 0.
        rows = []
        for radius, ring in zip(radii, data["rings"], strict=True):
            native = ring["inward_force_median_m_s2"]
            np.testing.assert_allclose(native, old[radius], rtol=1.e-10, atol=1.e-26)
            baryons = ring["newtonian_baryon_inward_median_m_s2"]
            qumond = ring["fixed_source_qumond_inward_median_m_s2"]
            row = dict(radius_proper_kpc=radius, native_m_s2=native,
                       cutout_newtonian_baryons_m_s2=baryons, cutout_qumond_baryons_m_s2=qumond,
                       native_leaves=ring["distinct_leaf_cells"])
            if model == "l":
                total = ring["newtonian_total_inward_median_m_s2"]
                path = dict(native_to_cutout_newtonian=total-native, remove_cdm=baryons-total,
                            switch_baryons_to_qumond=qumond-baryons)
                np.testing.assert_allclose(sum(path.values()), qumond-native, rtol=1.e-12, atol=1.e-25)
                row.update(cutout_newtonian_total_m_s2=total,
                           cutout_newtonian_cdm_m_s2=ring["newtonian_cdm_inward_median_m_s2"],
                           signed_lcdm_cutout_path_m_s2=path)
            rows.append(row)
        dx = data["baryon_source"]["cell_kpc"]
        windows[name] = dict(cell_proper_kpc=dx, width_proper_kpc=grid[1]*dx, masses_msun=mass, rings=rows)
    for k, v in windows["base"]["masses_msun"].items():
        np.testing.assert_allclose(v, windows["fine"]["masses_msun"][k], rtol=1.e-9, atol=0.)
    models[model] = dict(peak_box=frame["xyz_box"], windows=windows)
print(json.dumps(dict(redshift=1/state["l"]["aexp"]-1., step=state["l"]["step"], models=models,
                      scope="Signed ring forces at the two tagged gas peaks before stellar birth."),
                 indent=2, allow_nan=False))
PY
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 snapshots.txt report.json measurements.json \
    ./*.py validation.txt cdm_force.json >artifacts.sha256
echo G451_CDM_FORCE_REPLAY_VERIFIED >COMPLETE
