#!/bin/bash
#SBATCH --job-name=rar-g451-sky-check
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=5G
#SBATCH --time=00:18:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_sky_check_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_sky_check_%j.err
set -Eeuo pipefail
umask 077
module purge
unset LD_LIBRARY_PATH PYTHONPATH PYTHONOPTIMIZE PYTHONHOME
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1
[[ $rev =~ ^[a-f0-9]{40}$ ]]
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
pair=$base/analysis/g451_pair_update_1890162
(cd "$pair"; grep -Fxq 'G451_PAIR_VERIFIED step621' COMPLETE
 sha256sum --strict --status -c artifacts.sha256 sources.sha256)
read -r stage left right trailing <"$pair/snapshots.txt"
[[ $stage == step621 && -z $trailing && -f $left && -f $right && ! -L $left && ! -L $right ]]
out=$base/analysis/g451_sky_check_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum "$pair"/{COMPLETE,artifacts.sha256,sources.sha256} >parents.sha256
for model in l q; do
    if [[ $model == l ]]; then path=$left; else path=$right; fi
    [[ $path == "$base/runs/g451_step621_${model}_"* ]]
    root=$(dirname "$(dirname "$path")")
    (cd "$root"; grep -Fxq "G451_STEP621_VERIFIED $model" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    grep -Fxq "$(sha256sum "$root/checkpoint.sha256")" "$pair/sources.sha256"
    sha256sum "$root/checkpoint.sha256" >>parents.sha256
done
for f in g451_rar_epoch test_g451_rar_epoch g451_rar test_g451_rar rar_zoom_matched_rar \
         rar_zoom_force_convergence test_zoom_baryon_ring analyze_qumond_spherical_reference \
         rar_zoom_source rar_zoom_ring_forces rar_zoom_gas_rotation zoom_stellar_groups \
         g451_sky_rotation test_g451_sky_rotation ramses_snapshot_units ngc2403_radial_contrast \
         lcdm_g205_spatial_refinement_z49; do
    git -C "$repo" show "$rev:provenance/tools/$f.py" >"$f.py"
done
git -C "$repo" show "$rev:provenance/tools/g451_rar_epoch.sbatch" >rar_epoch.sbatch
bash -n rar_epoch.sbatch
echo 'Read two archived G451 snapshots in gas-peak frames. Test the sky projection. No new simulation dumps.' >policy.txt
py=/home/kjhan/miniconda3/bin/python
"$py" -sB -m unittest -v test_zoom_baryon_ring test_g451_rar test_g451_rar_epoch test_g451_sky_rotation >tests.txt 2>&1
"$py" -sB - "$pair" "$left" "$right" <<'PY' >native_view.json
import json
from pathlib import Path
import sys

import numpy as np
from g451_sky_rotation import measure

src, left, right = (Path(x) for x in sys.argv[1:])
pair = json.loads((src/"measurements.json").read_text())
r = np.array([.25, .5, 1., 2., 4., 8.])
middle = np.sqrt(r[1:]*r[:-1])
edges = np.r_[r[0]**2/middle[0], middle, r[-1]**2/middle[-1]]
out = dict(scope="Native pre-stellar gas-peak snapshots. Reader and projection test.")
for m, snap in (("l", left), ("q", right)):
    selection = pair["centre_rings"][m]
    tracer = selection["profiles"][selection["selections"]["tag"]]
    group = dict(centre_box=tracer["xyz_box"],
                 kinematics=dict(spin_axis=tracer["j_kpc_kms"], bulk_velocity_kms=tracer["bulk_kms"]))
    assert json.loads((src/"report.json").read_text())["models"][m]["active_stars"] == 0
    view = measure(snap, group, edges, 2*r[-1])
    assert len(view["views"]) == 24 and all(len(v["rings"]) == len(r) for v in view["views"])
    masses = [ring["cool_hydrogen_msun"] for v in view["views"] for ring in v["rings"]
              if ring["status"] != "no_cool_hydrogen"]
    assert len(masses) > len(r) and all(np.isfinite(masses)) and min(masses) > 0
    out[m] = dict(native_snapshot=str(snap), test_frame=group, hubble_kms_kpc=view["hubble_kms_kpc"],
                  evaluated_views=len(view["views"]), nonempty_view_annuli=len(masses),
                  qualified_fits=sum(ring["status"] == "ok" for v in view["views"] for ring in v["rings"]),
                  status_counts={flag:sum(ring["status"] == flag for v in view["views"] for ring in v["rings"])
                                 for flag in ("ok", "underresolved", "insufficient_azimuthal_support", "no_cool_hydrogen")})
print(json.dumps(out, indent=2, allow_nan=False))
PY
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revision.txt policy.txt parents.sha256 rar_epoch.sbatch *.py tests.txt native_view.json >artifacts.sha256
echo G451_SKY_CHECK_VERIFIED >COMPLETE
