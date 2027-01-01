#!/bin/bash
#SBATCH --job-name=rar-g451-los-replay
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=6G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_los_replay_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_los_replay_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONPATH PYTHONHOME PYTHONOPTIMIZE LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1 prior=$2
[[ $# == 2 && $rev =~ ^[a-f0-9]{40}$ && $prior =~ ^[a-f0-9]{40}$ ]]
test "$(git -C "$repo" rev-parse "$rev^")" = "$prior"
test "$SLURM_NTASKS" = 1
test "$SLURM_CPUS_PER_TASK" = 2
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
pair=$base/analysis/g451_pair_update_1890162
(cd "$pair"; grep -Fxq 'G451_PAIR_VERIFIED step621' COMPLETE; sha256sum --strict --status -c artifacts.sha256 sources.sha256)
read -r epoch left right extra <"$pair/snapshots.txt"
[[ $epoch == step621 && -z $extra ]]
out=$base/analysis/g451_los_replay_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n%s\n' "$rev" "$prior" >revisions.txt
sha256sum "$pair"/{COMPLETE,artifacts.sha256,sources.sha256,snapshots.txt} >parents.sha256
for spec in "l:$left" "q:$right"; do
    IFS=: read -r model path <<<"$spec"
    [[ $path == "$base/runs/g451_step621_${model}_"* && -f $path && ! -L $path ]]
    run=$(dirname "$(dirname "$path")")
    (cd "$run"; grep -Fxq "G451_STEP621_VERIFIED $model" COMPLETE
     sha256sum --strict --status -c artifacts.sha256 checkpoint.sha256)
    grep -Fxq "$(sha256sum "$run/checkpoint.sha256")" "$pair/sources.sha256"
    sha256sum "$run/checkpoint.sha256" >>parents.sha256
done
for tool in g451_sky_rotation g451_galaxy_figure lcdm_g205_spatial_refinement_z49 rar_zoom_gas_rotation \
            rar_zoom_matched_rar rar_zoom_force_convergence ngc2403_radial_contrast ramses_snapshot_units; do
    git -C "$repo" show "$rev:provenance/tools/$tool.py" >"$tool.py"
done
git -C "$repo" show "$prior:provenance/tools/g451_sky_rotation.py" >baseline_sky_rotation.py
git -C "$repo" show "$rev:provenance/results/g451_projected_rotation_1912382/native_view.json" >frames.json
cp "$pair/report.json" pair.json
export MPLCONFIGDIR=$out/mpl
/home/kjhan/miniconda3/bin/python -sB - "$left" "$right" <<'PY' >los-replay.json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import math
import sys

import numpy as np

import baseline_sky_rotation as baseline
import g451_sky_rotation as current


def stats(values):
    return dict(min=float(np.min(values)), median=float(np.median(values)), max=float(np.max(values))) if values else None


def difference(previous, new):
    if isinstance(previous, dict):
        return max((difference(v, new[k]) for k, v in previous.items()), default=0.)
    if isinstance(previous, list):
        return max((difference(a, b) for a, b in zip(previous, new, strict=True)), default=0.)
    if type(previous) is float:
        assert math.isclose(previous, new, rel_tol=2e-12, abs_tol=2e-12), (previous, new)
        return abs(previous - new)
    assert previous == new, (previous, new)
    return 0.


def report(model, path):
    original = json.loads(Path("frames.json").read_text())[model]
    assert path == original["native_snapshot"]
    assert json.loads(Path("pair.json").read_text())["models"][model]["active_stars"] == 0
    radii = np.array([.25, .5, 1., 2., 4., 8.])
    midpoints = np.sqrt(radii[1:]*radii[:-1])
    edges = np.r_[radii[0]**2/midpoints[0], midpoints, radii[-1]**2/midpoints[-1]]
    arguments = (Path(path), original["test_frame"], edges, 2*radii[-1])
    old = baseline.measure(*arguments, beam_widths=baseline.BEAM_FWHM_KPC)
    new = current.measure(*arguments, beam_widths=current.BEAM_FWHM_KPC)
    native = [ring for view in new["views"] for ring in view["rings"]]
    before = [ring for view in old["views"] for ring in view["rings"]]
    assert len(native) == len(before) == 144
    maximum = difference(before, native)
    bands = {}
    for width in current.BEAM_FWHM_KPC:
        old_rings = [r for v in old["beam_views"][width] for r in v["rings"]]
        rings = [r for v in new["beam_views"][width] for r in v["rings"]]
        maximum = max(maximum, difference(old_rings, rings))
        fields = ("los_fit_residual_rms_kms", "los_bulk_dispersion_rms_kms")
        eligible = [r for r in rings if r["status"] == "ok"]
        assert all(math.isfinite(r[k]) and r[k] >= 0. for r in eligible for k in fields)
        bands[str(width)] = dict(qualified_rings=len(eligible),
                                 **{k: stats([r[k] for r in eligible]) for k in fields})
    eligible = [r for r in native if r["status"] == "ok"]
    assert len(eligible) == original["qualified_fits"]
    residual = [r["los_fit_residual_rms_kms"] for r in eligible]
    assert all(math.isfinite(r) and r >= 0. for r in residual)
    return model, dict(snapshot=path, active_stars=0, status_counts=dict(Counter(r["status"] for r in native)),
                       native_los_fit_residual_rms_kms=stats(residual), beams=bands,
                       largest_difference_in_preexisting_numeric_fields=maximum)


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        inputs = [pool.submit(report, m, p) for m, p in zip("lq", sys.argv[1:], strict=True)]
        results = dict(future.result() for future in inputs)
    print(json.dumps(dict(scope="Verified historical gas-peak frames at redshift 48.98211.",
                          models=results), indent=2, allow_nan=False))
PY
sha256sum --strict --status -c parents.sha256
sha256sum job.sbatch revisions.txt parents.sha256 frames.json pair.json *.py los-replay.json >artifacts.sha256
echo G451_LOS_REPLAY_VERIFIED >COMPLETE
