#!/bin/bash
#SBATCH --job-name=rar-g451-ring-tracer
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=3G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_ring_tracer_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_ring_tracer_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
mode=${2:-rings}
[[ ($# == 1 || $# == 2) && $rev =~ ^[a-f0-9]{40}$ && ($mode == rings || $mode == apertures) ]]
[[ $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
show(){ git -C "$repo" show "$rev:provenance/tools/$1"; }
cmp "$0" <(show g451_ring_tracer_replay.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
src=$base/analysis/g451_pair_update_1890162
(cd "$src"
 test ! -e FAILED
 grep -Fxq 'G451_PAIR_VERIFIED step621' COMPLETE
 sha256sum --strict --status -c artifacts.sha256)
if [[ $mode == apertures ]]; then
    out=$base/analysis/g451_tracer_aperture_$SLURM_JOB_ID
    report_file=tracer_aperture.json
    marker=G451_TRACER_APERTURE_REPLAY_VERIFIED
else
    out=$base/analysis/g451_ring_tracer_$SLURM_JOB_ID
    report_file=ring_tracer.json
    marker=G451_RING_TRACER_REPLAY_VERIFIED
fi
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
cp "$src"/{snapshots.txt,report.json,measurements.json} .
sha256sum "$src"/{artifacts.sha256,COMPLETE,snapshots.txt,report.json,measurements.json} >parents.sha256
read -r stage l q extra <snapshots.txt
[[ $stage == step621 && -z $extra ]]
check_snapshot(){
    local model=$1 snapshot=$2 job=$3
    local run=$base/runs/g451_step621_${model}_$job
    [[ $snapshot == "$run/output_00004/data_00004.h5" && -f $snapshot && ! -L $snapshot ]]
    (cd "$run"
     grep -Fxq "G451_STEP621_VERIFIED $model" COMPLETE
     grep -Fq '  output_00004/data_00004.h5' checkpoint.sha256
     sha256sum --strict --status -c checkpoint.sha256)
}
check_snapshot l "$l" 1804836 &
left_check=$!
check_snapshot q "$q" 1804835 &
right_check=$!
wait "$left_check"
wait "$right_check"
for model in l q; do
    run=$(dirname "$(dirname "${!model}")")
    sha256sum "$run"/{COMPLETE,checkpoint.sha256} >>parents.sha256
done
for name in rar_zoom_ring_forces rar_zoom_gas_rotation lcdm_g205_spatial_refinement_z49 \
    ramses_snapshot_units ngc2403_radial_contrast; do show "$name.py" >"$name.py"; done
/home/kjhan/miniconda3/bin/python -sB - "$l" "$q" "$mode" <<'PY' >"$report_file"
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from rar_zoom_ring_forces import measure, tracer_apertures
from ramses_snapshot_units import physical_units


def replay_apertures(path, state, history, index):
    names = list(history["profiles"])
    centres = [history["profiles"][name]["xyz_box"] for name in names]
    with h5py.File(path, "r") as handle:
        header = handle["header"].attrs
        aexp, box, h0 = (np.asarray(header[key]).item() for key in ("aexp", "boxlen_ini", "h0"))
        np.testing.assert_allclose(aexp, state["aexp"], rtol=1.e-11, atol=0)
        width = physical_units(path, aexp, box, h0).box_kpc
        small = tracer_apertures(handle, centres, width, index, half_width_kpc=.5)
        main = tracer_apertures(handle, centres, width, index)
    frames = {}
    for name, centre, inner, outer in zip(names, centres, small, main, strict=True):
        assert inner["central_amr_level"] == outer["central_amr_level"]
        assert inner["central_g451_gas_fraction"] == outer["central_g451_gas_fraction"]
        frames[name] = dict(centre_box=centre, inner_aperture=inner["g451_gas_aperture"], **outer)
    return dict(active_stars=state["active_stars"], physical_box_kpc=width, frames=frames)


def replay(path, state, history, index):
    results = {}
    for name, frame in history["profiles"].items():
        old = frame["rings"]
        radii = [row["r_kpc"] for row in old]
        data = measure(path, radii, [0.], frame["xyz_box"], frame["j_kpc_kms"], 64,
                       ideal_gas_systemic_kms=frame["bulk_kms"], tracer_density_index=index)
        np.testing.assert_allclose(data["scale_factor"], state["aexp"], rtol=1.e-11)
        rows = []
        for previous, ring in zip(old, data["rings"], strict=True):
            gas = ring["gas"]
            assert previous["distinct_cells"] == ring["distinct_leaf_cells"]
            assert previous["centre_hits"] == ring["azimuths_in_center_leaf"]
            np.testing.assert_allclose(
                [gas["mean_vphi_km_s"], gas["rms_vr_km_s"], np.sqrt(gas["variance_vphi_km2_s2"])],
                [previous["vphi_kms"], previous["vr_rms_kms"], previous["sigma_phi_kms"]],
                rtol=1.e-10, atol=1.e-14,
            )
            groups = gas["gas_tracer"]
            np.testing.assert_allclose(sum(row["sampled_density_fraction"] for row in groups.values()), 1.)
            mean = sum(row["sampled_density_fraction"] * row["mean_vphi_km_s"]
                       for row in groups.values() if row["mean_vphi_km_s"] is not None)
            np.testing.assert_allclose(mean, gas["mean_vphi_km_s"], rtol=1.e-10, atol=1.e-14)
            resolved = not previous["centre_hits"] and previous["r_kpc"] >= 2 * previous["max_cell_kpc"]
            rows.append(dict(radius_proper_kpc=previous["r_kpc"], spatially_resolved=resolved,
                             all_gas_vphi_km_s=mean, all_gas_rms_vr_km_s=gas["rms_vr_km_s"],
                             gas_tracer=groups))
        results[name] = dict(centre_box=frame["xyz_box"], rings=rows)
    return dict(active_stars=state["active_stars"], selections=history["selections"], frames=results)


report = json.loads(Path("report.json").read_text())
assert report["stage"] == "step621" and report["scope"] == "pair"
states = report["models"]
frames = json.loads(Path("measurements.json").read_text())["centre_rings"]
np.testing.assert_allclose(states["l"]["aexp"], states["q"]["aexp"], rtol=1.e-11)
analyse = replay_apertures if sys.argv[3] == "apertures" else replay
with ThreadPoolExecutor(max_workers=2) as pool:
    jobs = {key: pool.submit(analyse, Path(path), states[key], frames[key], index)
            for key, path, index in zip(("l", "q"), sys.argv[1:3], (18, 19), strict=True)}
    models = {key: job.result() for key, job in jobs.items()}
print(json.dumps(dict(z=1. / states["l"]["aexp"] - 1., models=models,
                      scope="Gas-peak frames in the verified paired checkpoint before stellar birth."),
                 indent=2, allow_nan=False))
PY
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 snapshots.txt report.json measurements.json \
    ./*.py "$report_file" >artifacts.sha256
echo "$marker" >COMPLETE
