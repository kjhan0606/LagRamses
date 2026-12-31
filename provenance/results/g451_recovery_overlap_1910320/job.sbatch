#!/bin/bash
#SBATCH --job-name=rar-g451-recovery-overlap
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=1G
#SBATCH --time=00:04:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_recovery_overlap_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_recovery_overlap_%j.err
set -Eeuo pipefail
umask 077
module purge
unset PYTHONOPTIMIZE PYTHONPATH PYTHONHOME LD_LIBRARY_PATH
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=466801ee1975234bc8c754c7769dd97ed46897ca
out="$base/analysis/g451_recovery_overlap_$SLURM_JOB_ID"
mkdir "$out"
cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" >revision.txt
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
for tool in check_grafic_zoom_reader check_qumond_cosmo_step; do
    git -C "$repo" show "$rev:tests/$tool.py" >"$tool.py"
done
git -C "$repo" show "$rev:provenance/tools/zoom_resume.py" >zoom_resume.py
sacct -n -P -j 1907888,1910061,1804895 -o JobID,State,ExitCode,AllocCPUS,MaxRSS >slurm.psv
/home/kjhan/miniconda3/bin/python -sB - "$base" >comparison.json <<'PY'
import hashlib
import json
from pathlib import Path
import re
import sys

import numpy as np

from check_qumond_cosmo_step import records
from zoom_resume import check_layout

base = Path(sys.argv[1])
old, recovered, lcdm = (
    base / "runs" / f"g451_z39_{tag}" for tag in ("q_1907888", "q_1910061", "l_1804895")
)
steps = np.arange(621, 648)
time_line = re.compile(rb"(?m)^[ \t]*Total running time:[ \t]*(\S+)[ \t]*s[ \t]*\r?\n")

def digest(contents):
    return hashlib.sha256(contents).hexdigest()

def capture(root, count=None):
    log = (root / "rank_0.log").read_bytes()
    wall = list(time_line.finditer(log))
    if count is not None:
        wall = wall[:count]
        assert len(wall) == count
    data = log[:wall[-1].end()]
    times = np.array([float(row[1]) for row in wall])
    assert len(times) and np.all(np.diff(times) > 0.)
    return data.decode(), times, dict(path=str(root / "rank_0.log"), bytes=len(data), sha256=digest(data))

def native(log, tag, columns):
    return records(re.sub(r"RAR_GLOBAL_INVENTORY_V1\s*", "RAR_GLOBAL_INVENTORY_V1", log),
                   "RAR_GLOBAL_INVENTORY_V1"+tag, columns)

def population(rows):
    row = rows[-1]
    nvar = int(row[2])
    assert len(row) == nvar + 15
    return dict(logged_step=int(row[0]), aexp=row[1], z=1/row[1]-1,
                leaf_cells=int(row[nvar+3]), stars=int(row[nvar+6]), sinks=int(row[-1]))

def measure(root, ranks):
    log, wall, source = capture(root, len(steps))
    check_layout("q", log, 16, ranks, 0)
    clock = records(log, "RAR_QUMOND_EVOLVE_END_V1", 5)
    restore = records(log, "RAR_QUMOND_RESTART_CLOCK_V1", 3)
    force = records(log, "RAR_QUMOND_PUBLICATION_V1", 10)
    gas = native(log, "after_native_birth", 34)
    np.testing.assert_array_equal(clock[:, 0], steps)
    np.testing.assert_array_equal(gas[:, 0], steps)
    np.testing.assert_array_equal(force[:, 0], np.r_[steps[0], np.repeat(steps, 3)])
    assert restore.shape == (1, 3) and restore[0, 0] == steps[0]
    assert np.all(force[:, 9] > 0) and np.all(gas[:, 3] > 0)
    assert np.all(gas[:, 2] == 19) and not gas[:, 23:].any()
    assert np.max(np.abs(force[:, 5:7])) <= 1e-9
    assert np.max(np.abs(force[:, 7])) <= 1e-12
    return clock, restore, force, gas, wall, source

checkpoint = "output_00004/data_00004.h5"
assert (old / checkpoint).samefile(recovered / checkpoint)
deck = (old / "effective.nml").read_bytes()
assert deck == (recovered / "effective.nml").read_bytes()
assert (old / "zoom_hydro_runtime.sh").read_bytes() == (recovered / "zoom_hydro_runtime.sh").read_bytes()

c16, restart16, f16, g16, wall16, source16 = measure(old, 16)
c64, restart64, f64, g64, wall64, source64 = measure(recovered, 64)
np.testing.assert_allclose(restart16, restart64, rtol=1e-13, atol=1e-12)
np.testing.assert_allclose(c16, c64, rtol=1e-10, atol=1e-13)
np.testing.assert_allclose(f16[:, :3], f64[:, :3], rtol=0, atol=1e-11)
np.testing.assert_array_equal(g16[:, 22:], g64[:, 22:])
np.testing.assert_allclose(g16[:, 1], g64[:, 1], rtol=1e-11, atol=0)
scalar = np.r_[3, 7:22]
np.testing.assert_allclose(g16[:, scalar], g64[:, scalar], rtol=1e-7, atol=1e-25)
np.testing.assert_allclose(f16[:, 9], f64[:, 9], rtol=1e-7, atol=0)

q_log, q_wall, q_source = capture(recovered)
l_log, _, l_source = capture(lcdm)
q_native = native(q_log, "after_native_birth", 34)
l_native = native(l_log, "after_cooling", 33)
q_live = population(q_native)
assert len(q_wall) == len(q_native) and q_live["logged_step"] >= steps[-1]
mass_momentum_factor = np.sqrt(2 * g16[:, 3] * g16[:, 7])
clock_seconds_16, clock_seconds_64 = [float(np.diff(w).mean()) for w in (wall16, wall64)]
q_verify = records(q_log, "RAR_QUMOND_PUBLICATION_V1", 10)
assert np.max(np.abs(q_verify[:, 5:7])) <= 1e-9

print(json.dumps(dict(
    first_completed_state=622, last_common_completed_state=648,
    shared_updates=len(steps), matched_force_records=len(f16),
    final_overlap_population=population(g64),
    matched_deck_sha256=digest(deck), same_checkpoint=str((recovered/checkpoint).resolve()),
    binaries={str(r): digest((d/"ramses_final3d").read_bytes())
              for r, d in ((16, old), (64, recovered))},
    sources=dict(overlap16=source16, overlap64=source64, qumond_live=q_source, lcdm_live=l_source),
    maximum_absolute_clock_change=float(np.max(np.abs(c64[:,1:] - c16[:,1:]))),
    maximum_absolute_scale_factor_change=float(np.max(np.abs(g64[:,1] - g16[:,1]))),
    maximum_relative_force_rms_change=float(np.max(np.abs(f64[:,9]/f16[:,9]-1.))),
    maximum_relative_gas_mass_change=float(np.max(np.abs(g64[:,3]/g16[:,3]-1.))),
    maximum_relative_gas_energy_change=float(np.max(np.abs(g64[:,7]/g16[:,7]-1.))),
    maximum_absolute_momentum_change_code=float(np.max(np.abs(g64[:,4:7]-g16[:,4:7]))),
    maximum_momentum_change_over_sqrt_2ME=float(np.max(
        np.linalg.norm(g64[:,4:7]-g16[:,4:7],axis=1)/mass_momentum_factor)),
    peak_relative_poisson_residual=dict(
        old16=float(np.max(np.abs(f16[:,5:7]))),
        recovered64_overlap=float(np.max(np.abs(f64[:,5:7]))),
        recovered64_at_latest=float(np.max(np.abs(q_verify[:,5:7])))),
    wall_seconds_per_coarse_step_16=clock_seconds_16,
    wall_seconds_per_coarse_step_64=clock_seconds_64,
    ratio_of_wall_times=clock_seconds_16/clock_seconds_64,
    latest_inventory=dict(qumond=q_live,lcdm=population(l_native))), indent=2, allow_nan=False))
PY
sha256sum job.sbatch revision.txt *.py slurm.psv comparison.json >artifacts.sha256
echo G451_RECOVERY_OVERLAP_VERIFIED >COMPLETE
