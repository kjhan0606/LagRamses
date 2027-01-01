#!/bin/bash
#SBATCH --job-name=rar-g451-outer-rar-replay
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:20:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_outer_rar_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_outer_rar_replay_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $# == 1 && $rev =~ ^[a-f0-9]{40}$ && $SLURM_NTASKS == 1 && $SLURM_CPUS_PER_TASK == 2 ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
pair=$base/analysis/g451_pair_update_1890162
(cd "$pair"
 grep -Fxq 'G451_PAIR_VERIFIED step621' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 sources.sha256)
read -r epoch left right extra <"$pair/snapshots.txt"
[[ $epoch == step621 && -z $extra ]]
out=$base/analysis/g451_outer_rar_replay_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
sha256sum "$pair"/{COMPLETE,artifacts.sha256,sources.sha256,snapshots.txt,report.json} >parents.sha256
for spec in "l:$left" "q:$right"; do
    IFS=: read -r model path <<<"$spec"
    [[ $path == "$base/runs/g451_step621_${model}_"* && -f $path && ! -L $path ]]
    run=$(dirname "$(dirname "$path")")
    (cd "$run"; grep -Fxq "G451_STEP621_VERIFIED $model" COMPLETE
     sha256sum --strict --status -c checkpoint.sha256)
    grep -Fxq "$(sha256sum "$run/checkpoint.sha256")" "$pair/sources.sha256"
    sha256sum "$run/checkpoint.sha256" >>parents.sha256
done
for f in g451_rar_epoch g451_rar g451_sky_rotation g451_galaxy_figure rar_zoom_ring_forces rar_zoom_source \
    rar_zoom_gas_rotation rar_zoom_matched_rar rar_zoom_force_convergence analyze_qumond_spherical_reference \
    zoom_stellar_groups ramses_snapshot_units ngc2403_radial_contrast lcdm_g205_spatial_refinement_z49; do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
git -C "$repo" show "$rev:provenance/results/g451_projected_rotation_1912382/native_view.json" >frames.json
cp "$pair/report.json" .
/home/kjhan/miniconda3/bin/python -sB - "$left" "$right" <<'PY' >outer-replay.json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_rar import reduce_ring
from g451_rar_epoch import L13_RADII_KPC, TAG_SLOT, source_level
from g451_sky_rotation import measure as sky, BEAM_FWHM_KPC
from ramses_snapshot_units import physical_units
from rar_zoom_ring_forces import measure


def extract(model, path):
    path = Path(path)
    frames = json.loads(Path("frames.json").read_text())
    verification = json.loads(Path("report.json").read_text())
    assert str(path) == frames[model]["native_snapshot"] and verification["models"][model]["active_stars"] == 0
    frame = frames[model]["test_frame"]
    with h5py.File(path, "r") as f:
        h = f["header"].attrs
        a, box, h0, om = (h[key].item() for key in ("aexp", "boxlen_ini", "h0", "omega_m"))
    units = physical_units(path, a, box, h0, om)
    r = np.array(L13_RADII_KPC)
    middle = np.sqrt(r[:-1]*r[1:])
    edges = np.r_[r[0]**2/middle[0], middle, r[-1]**2/middle[-1]]
    size = 128
    level = source_level(units.box_kpc, r[-1], size)
    grids = {"base": (level,size), "fine": (level+1,2*size), "wide": (level,2*size)}
    kinematics = frame["kinematics"]
    # Run the production source layouts in the verified gas frame.
    sources = {name: measure(path, r, [0.], frame["centre_box"], kinematics["spin_axis"], 64,
                               ideal_gas_systemic_kms=kinematics["bulk_velocity_kms"],
                               baryon_grid=grid, baryon_anchor_level=level, fixed_source_qumond=True,
                               fixed_source_cdm=model=="l", tracer_density_index=TAG_SLOT[model])
               for name,grid in grids.items()}
    base, fine = (sources[k]["baryon_source"] for k in ("base","fine"))
    np.testing.assert_array_equal(np.array(base["start"])*2, fine["start"])
    for species, value in base["mass_msun"].items():
        np.testing.assert_allclose(value, fine["mass_msun"][species], rtol=1.e-9, atol=0.)
    rows = [reduce_ring({key:value["rings"][i] for key,value in sources.items()}, base["cell_kpc"])
            for i in range(len(r))]
    assert rows[-1]["radius_kpc"] == 20.87
    projection = sky(path, frame, edges, 2*r[-1], beam_widths=BEAM_FWHM_KPC)
    assert len(projection["views"]) == 24 and all(len(v["rings"]) == len(r) for v in projection["views"])
    tracks = {}
    for fwhm, views in projection["beam_views"].items():
        assert len(views) == 24
        tracks[str(fwhm)] = dict(Counter(row["status"] for view in views for row in view["rings"]))
    return model, dict(snapshot=str(path), redshift=1/a-1, active_stars=0, box_proper_kpc=units.box_kpc,
                       force_cell_proper_kpc={name: result["baryon_source"]["cell_kpc"] for name,result in sources.items()},
                       annuli=[dict(radius_proper_kpc=row["radius_kpc"], native_leaves=row["native_leaves"],
                                    gbar_m_s2=row["g_bar"], flags=row["flags"]) for row in rows],
                       projected_status_by_beam=tracks)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        tasks = [pool.submit(extract, m, path) for m, path in zip("lq", sys.argv[1:], strict=True)]
        results = dict(task.result() for task in tasks)
    print(json.dumps(dict(scope="Read-only outer force and projection checks in archived pre-stellar gas frames.",
                          models=results), indent=2, allow_nan=False))
PY
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt parents.sha256 frames.json report.json *.py outer-replay.json >artifacts.sha256
echo G451_OUTER_RAR_REPLAY_VERIFIED >COMPLETE
