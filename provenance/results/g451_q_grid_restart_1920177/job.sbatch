#!/bin/bash
#SBATCH --job-name=rar-g451-q-grid-restart
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:05:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_grid_restart_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_grid_restart_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
archive=$base/runs/g451_q_transition_Zlm22Usm
fixture=$base/runs/g451_live_epoch_asCoYWrs
control=$archive/l13/b/resume
input=$archive/l13/b/cut/output_00001
release=$base/builds/g451_l13_q_birth_sync_1916390
rev=$1
root=$2
[[ $# == 2 && $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_q_grid_restart.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 256*1024**2 ))

if [[ $root == stage ]]; then
    root=$(mktemp -d "$base/runs/g451_q_grid_restart_XXXXXXXX")
    cd "$root"
    show provenance/results/g451_q_transition_1919507/snapshots.sha256 |
        awk '$2=="l13/b/cut/output_00001/data_00001.h5" || $2=="l13/b/resume/output_00002/data_00002.h5"' \
        >reference.sha256
    test "$(wc -l <reference.sha256)" -eq 2
    (cd "$archive"; sha256sum --strict --status -c "$root/reference.sha256")
    show provenance/tools/g451_l13_q_birth_sync.sha256 >release.sha256
    (cd "$release"; sha256sum --strict --status -c "$root/release.sha256" parents.sha256)
    (cd "$fixture"; awk '$2 ~ /^b\//' inputs.sha256 | sha256sum --strict --status -c -)
    printf '%s\n' "$rev" >revision.txt
    cp "$archive/runtime.sh" runtime.sh
    mkdir -p b/resume
    for name in ssp ic3 ic4 ic5; do ln -s "$archive/l13/b/$name" "b/$name"; done
    ln -s "$input" b/resume/output_00001
    grep -Fxq ' ngridtot=120000' "$control/effective.nml"
    # Increase the existing 30016 slots per rank by 25%, rounded to a 64-slot block.
    sed 's/^ ngridtot=120000$/ ngridtot=150272/' "$control/effective.nml" >b/resume/effective.nml
    for entry in 'nrestart=1' 'nstepmax=20' 'noutput=1' 'aout=0.02024' \
        'tout=1.0d100' 'match_aout=.true.' 'foutput=1000000000' 'fbackup=1000000000' \
        'ngridtot=150272' 'ngridmax_auto=.false.'; do
        grep -Fxq " $entry" b/resume/effective.nml
    done
    {
        realpath b/resume/effective.nml
        echo "Small live QUMOND restart on 4 ranks. Only ngridtot changes."
        echo "One new snapshot at a=0.02024 (z=48.407), expected 43 MiB, bound 52 MiB. No backups."
        echo "Staging free bytes $free. Diagnostic allowance 256 MiB."
    } >output_policy.txt
    sha256sum "$control/"{effective.nml,runtime.txt,output_00002/COMPLETE,output_00002/header_00002.txt} \
        "$input/COMPLETE" "$archive/runtime.sh" "$fixture/inputs.sha256" >parents.sha256
    sha256sum revision.txt runtime.sh release.sha256 reference.sha256 output_policy.txt parents.sha256 \
        b/resume/effective.nml >stage.sha256
    cat output_policy.txt
    printf 'GRID_RESTART_ROOT=%s\n' "$root"
    exit 0
fi

[[ $root == "$base"/runs/g451_q_grid_restart_???????? && $SLURM_NTASKS == 4 &&
   $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 2048 ]]
cd "$root"
test "$root" = "$(pwd -P)"
mkdir claimed
printf '%s\n' "$SLURM_JOB_ID" >claimed/id
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
cmp revision.txt <(printf '%s\n' "$rev")
sha256sum --strict --status -c stage.sha256 parents.sha256
(cd "$archive"; sha256sum --strict --status -c "$root/reference.sha256")
(cd "$release"; sha256sum --strict --status -c "$root/release.sha256" parents.sha256)
(cd "$fixture"; awk '$2 ~ /^b\//' inputs.sha256 | sha256sum --strict --status -c -)
for mod in g451_live_epoch_check g451_live_header g451_live_audit g451_qbh_pair \
    g451_stellar_ranks g451_repack g451_hilbert zoom_resume g434_sink_tree_summary \
    g451_population peak_qpp_p3_epoch ramses_snapshot_units; do
    show "provenance/tools/$mod.py" >"$mod.py"
done
for mod in check_grafic_zoom_reader check_qumond_cosmo_step; do show "tests/$mod.py" >"$mod.py"; done
show patch/cuRamses/hilbert.f90 >hilbert.f90
sha256sum job.sbatch claimed/id *.py hilbert.f90 stage.sha256 >inputs.sha256
cat output_policy.txt
(
    model=q
    out=$root/b
    source "$root/runtime.sh"
    unset RAR_QUMOND_SECANT_GUESS
    export RAR_QUMOND_EVOLVE_DT=0.05 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
    export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_HDF5_PRESERVE_HILBERT=1
    export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_SINK_SITE_LEDGER=1
    cd "$out/resume"
    for name in ssp ic3 ic4 ic5; do test "../$name" -ef "$archive/l13/b/$name"; done
    test output_00001 -ef "$input"
    grep -Fxq 00001 output_00001/COMPLETE
    env | grep -E '^(RAR_|PHASE0_)' | LC_ALL=C sort >runtime.txt
    cmp runtime.txt <(sed "s|$archive/l13/b/|$out/|g" "$control/runtime.txt" | grep -E '^(RAR_|PHASE0_)')
    shopt -s nullglob
    dumps=(output_* backup_*)
    [[ ${dumps[*]} == output_00001 ]]
    srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
        --output=rank_%t.log --error=rank_%t.log "$release/ramses_final3d" effective.nml </dev/null
    for marker in 'Run completed' RAR_QUMOND_FFT_PRECOND_V1 RAR_QUMOND_EVOLVE_END_V1; do
        grep -Fq "$marker" rank_0.log
    done
    if grep -Eiq 'failed to converge|did not converge|NaN/Inf detected|ERROR:|FATAL:|MPI_ABORT|godunov[+]sync lev=|Too many iterations in solve_cooling|NA[Nn]_CHK.*= *[1-9]|neg_cells= *[1-9]' rank_*.log; then
        exit 1
    fi
    dumps=(output_* backup_*)
    logs=(rank_*.log)
    [[ ${dumps[*]} == 'output_00001 output_00002' && ${#logs[@]} == 4 ]]
    grep -Fxq 00002 output_00002/COMPLETE
    test "$(stat -c %s output_00002/data_00002.h5)" -le 54525952
)
env -u LD_LIBRARY_PATH -u PYTHONPATH -u PYTHONHOME -u PYTHONOPTIMIZE OPENBLAS_NUM_THREADS=1 \
    /home/kjhan/miniconda3/bin/python -sB - "$input" "$control" <<'PY' >comparison.json
import json
from pathlib import Path
import sys

import h5py
import numpy as np

from g451_live_epoch_check import compare, path, sources

parent, control = map(Path, sys.argv[1:])
changed = Path("b/resume")
reference_disk, changed_disk = (arm / "output_00002" for arm in (control, changed))
with h5py.File(path(parent), "r") as original:
    assert original["header"].attrs["ngridmax"].item() == 30016
    measured = compare(reference_disk, changed_disk, original, "q", 4, 4, .02024, 2)
with h5py.File(path(reference_disk), "r") as original, h5py.File(path(changed_disk), "r") as enlarged:
    limits = [handle["header"].attrs["ngridmax"].item() for handle in (original, enlarged)]
    assert limits == [30016, 37568]
    np.testing.assert_array_equal(original["sinks/idsink"][:], enlarged["sinks/idsink"][:])

def scaled_errors(record):
    if isinstance(record, dict):
        if "scaled" in record:
            yield record["scaled"]
        else:
            for value in record.values():
                yield from scaled_errors(value)

channels = ("grid", "header", "stars", "clouds", "sinks")
errors = {key: max(scaled_errors(measured[key]), default=0.) for key in channels}
if max(errors.values()) > 1.e-7:
    raise ValueError(f"Changing AMR capacity altered the saved state: {errors}")
reference, variation = (sources([arm], 4, "q") for arm in (control, changed))
assert reference["agn_deposited"] > 0 and reference["total_returned_msun"] > 0
for key in reference:
    if key != "max_poisson_residual":
        np.testing.assert_allclose(reference[key], variation[key], rtol=1.e-8, atol=0.)
print(json.dumps(dict(grid_slots_per_rank=limits, counters=measured["counts"], max_scaled_error=errors,
                      sources=dict(reference=reference, enlarged=variation), comparison=measured),
                 indent=2, allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256 stage.sha256 parents.sha256
sha256sum b/resume/output_00002/{COMPLETE,data_00002.h5,info_00002.txt,header_00002.txt} >snapshot.sha256
sha256sum b/resume/{rank_*.log,runtime.txt} >logs.sha256
sha256sum inputs.sha256 snapshot.sha256 logs.sha256 comparison.json >artifacts.sha256
echo G451_Q_GRID_RESTART_VERIFIED >COMPLETE
