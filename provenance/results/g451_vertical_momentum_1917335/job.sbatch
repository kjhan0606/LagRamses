#!/bin/bash
#SBATCH --job-name=rar-g451-vertical-momentum
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_vertical_momentum_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_vertical_momentum_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
pair=$base/analysis/g451_pair_update_1890162
(cd "$pair"
 grep -Fxq 'G451_PAIR_VERIFIED step621' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 sources.sha256)
read -r epoch left right extra <"$pair/snapshots.txt"
[[ $epoch == step621 && -z $extra ]]
out=$base/analysis/g451_vertical_momentum_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
printf '%s\n' 'Read-only native ring and velocity analysis. No simulation outputs or backups.' >policy.txt
sha256sum "$pair"/{COMPLETE,artifacts.sha256,sources.sha256,snapshots.txt,report.json} >parents.sha256
for spec in "l:$left" "q:$right"; do
    IFS=: read -r model path <<<"$spec"
    [[ $path == "$base/runs/g451_step621_"* && -f $path && ! -L $path ]]
    run=$(dirname "$(dirname "$path")")
    [[ $(basename "$run") == g451_step621_"$model"_* ]]
    (cd "$run"
     grep -Fxq "G451_STEP621_VERIFIED $model" COMPLETE
     sha256sum --strict --status -c checkpoint.sha256)
    grep -Fxq "$(sha256sum "$run/checkpoint.sha256")" "$pair/sources.sha256"
    sha256sum "$run/checkpoint.sha256" >>parents.sha256
done
for f in g451_rar g451_rar_epoch rar_zoom_ring_forces rar_zoom_gas_rotation \
    rar_zoom_matched_rar rar_zoom_force_convergence rar_zoom_source analyze_qumond_spherical_reference \
    zoom_stellar_groups ramses_snapshot_units ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49; do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
git -C "$repo" show "$rev:provenance/results/g451_projected_rotation_1912382/native_view.json" >frames.json
cp "$pair/report.json" pair.json
/home/kjhan/miniconda3/bin/python -sB - "$left" "$right" <<'PY' >vertical.json
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

from g451_rar import VERTICAL_HALF_HEIGHTS_KPC, add_vertical_momentum, radial_momentum_terms
from g451_rar_epoch import L13_RADII_KPC
from rar_zoom_ring_forces import measure

frames = json.loads(Path("frames.json").read_text())
pair = json.loads(Path("pair.json").read_text())
radii = list(L13_RADII_KPC)
def measure_branch(model, snapshot):
    if str(snapshot) != frames[model]["native_snapshot"] or pair["models"][model]["active_stars"] != 0:
        raise ValueError("Expected the verified G451 pre-stellar frame")
    frame = frames[model]["test_frame"]
    centre, motion = frame["centre_box"], frame["kinematics"]
    native = measure(snapshot, radii, [0.], centre, motion["spin_axis"], 64,
                     ideal_gas_systemic_kms=motion["bulk_velocity_kms"])
    source = native["rings"]
    support = {tuple(row["radii_kpc"]): row for row in native["radial_support"]}
    rings = []
    for index, row in enumerate(source):
        neighbours = slice(max(0, index-1), index+2)
        stencil = support.get(tuple(radii[neighbours]))
        if stencil is not None:
            hit = any(ring["azimuths_in_center_leaf"] for ring in source[neighbours])
            stencil = dict(stencil, overlaps_centre_cell=hit)
        rings.append(dict(radius_kpc=row["radius_physical_kpc"], vphi_kms=row["gas"]["mean_vphi_km_s"],
                          radial_momentum=radial_momentum_terms(row, stencil)))
    add_vertical_momentum(snapshot, rings, centre, motion, 64)
    coverage = []
    for column, half_height in enumerate(VERTICAL_HALF_HEIGHTS_KPC):
        by_radius = [(r["radius_kpc"], r["radial_momentum"]["vertical_samples"][column]) for r in rings]
        coverage.append(dict(half_height_proper_kpc=half_height,
                             distinct_leaf_radii_kpc=[r for r, row in by_radius
                                                     if row["vertical_flux_term_km2_s2"] is not None],
                             spatial_balance_radii_kpc=[r for r, row in by_radius
                                                        if row["gravity_minus_spatial_terms_km2_s2"] is not None]))
    return model, dict(snapshot=str(snapshot), aexp=native["scale_factor"], rings=rings, coverage=coverage)


with ProcessPoolExecutor(max_workers=2) as pool:
    tasks = [pool.submit(measure_branch, model, snapshot)
             for model, snapshot in zip("lq", map(Path, sys.argv[1:]), strict=True)]
    results = dict(task.result() for task in tasks)
print(json.dumps(dict(scope="Native gas-peak frames before stellar birth. Momentum terms use peculiar velocities.",
                      models=results), allow_nan=False, indent=2))
PY
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt policy.txt parents.sha256 frames.json pair.json *.py vertical.json >artifacts.sha256
echo G451_VERTICAL_MOMENTUM_VERIFIED >COMPLETE
