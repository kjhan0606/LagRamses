#!/bin/bash
#SBATCH --job-name=rar-g451-q-force-reuse
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_force_reuse_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_force_reuse_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g451_l13_initial_q_1914857
origin=$base/builds/peak_morton_1793072
pilot=$base/runs/g451_first_q_1914869
fixture=$base/runs/astra_sequential_seed_run_1781748
runtime=patch/lagRamses/qumond_composite_runtime.f90
rev=$1
root=$2
[[ $# == 2 && $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_q_force_reuse.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base" | tail -1)
((free > 1024**3))
arms=(empty_reference empty_reuse live_reference live_reuse)

if [[ $root == stage ]]; then
    root=$(mktemp -d "$base/runs/g451_q_force_reuse_XXXXXXXX")
    cd "$root"
    (cd "$build"; grep -Fxq G451_L13_Q_INITIAL_BALANCE_BUILD_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 parent.sha256 binary.sha256)
    cmp "$build/source/bin/ramses_final3d" "$pilot/ramses_final3d"
    (cd "$origin"; sha256sum --strict --status -c inputs.sha256)
    (cd "$fixture"; grep -Fxq SEQUENTIAL_SEED_RESTART_VERIFIED COMPLETE
     sha256sum --strict --status -c inputs.sha256)
    mkdir -p patch/lagRamses "${arms[@]}"
    cp "$origin/source/patch/lagRamses/"{amr_index.h,qumond_composite_runtime.f90} patch/lagRamses/
    git -C "$repo" diff --unified=1 "$rev^" "$rev" -- "$runtime" >reuse.patch
    test -s reuse.patch
    patch --batch --fuzz=0 -p1 <reuse.patch
    for name in ic3 ic4 ic5 ssp; do ln -s "$fixture/$name" "$name"; done
    sed 's/^ foutput=4$/ foutput=8/' "$fixture/continuous/effective.nml" >live_reference/effective.nml
    sed -e 's/^ n_star=0.01$/ n_star=1.0d6/' -e 's/^ create_sinks=\.true\.$/ create_sinks=.false./' \
        live_reference/effective.nml >empty_reference/effective.nml
    grep -Fxq ' n_star=1.0d6' empty_reference/effective.nml
    grep -Fxq ' create_sinks=.false.' empty_reference/effective.nml
    grep -Fxq ' create_sinks=.true.' live_reference/effective.nml
    cp live_reference/effective.nml live_reuse/effective.nml
    cp empty_reference/effective.nml empty_reuse/effective.nml
    for arm in "${arms[@]}"; do
        for entry in 'nrestart=0' 'nstepmax=8' 'noutput=1' 'aout=1.1' 'tout=1.0d100' \
            'foutput=8' 'fbackup=1000000000' 'use_mond=.true.'; do
            grep -Fxq " $entry" "$arm/effective.nml"
        done
    done
    printf '%s\n' "$rev" >revision.txt
    {
        realpath {empty,live}_{reference,reuse}/effective.nml
        echo "Eight common QUMOND steps on the existing small mesh, with four MPI ranks."
        echo "Run both solver paths on an empty roster and both on the original star and black hole seeding deck."
        echo "One scheduled step-8 snapshot per run at a≈0.02025365 (z≈48.37), about 43 MiB each."
        echo "The a=1.1 output is unreachable, foutput=8, fbackup=1000000000. Zero backups."
        echo "Staging free bytes $free. Total build, logs and output allowance 1 GiB."
    } >output_policy.txt
    sha256sum "$build/"{artifacts.sha256,binary.sha256,unchanged.sha256,link.txt,compiler.txt} \
        "$origin/"{make.log,inputs.sha256} "$origin/source/$runtime" \
        "$fixture/"{inputs.sha256,continuous/effective.nml} "$pilot/ramses_final3d" >parents.sha256
    sha256sum revision.txt output_policy.txt parents.sha256 reuse.patch patch/lagRamses/* \
        {empty,live}_{reference,reuse}/effective.nml >stage.sha256
    cat output_policy.txt
    printf 'FORCE_REUSE_ROOT=%s\n' "$root"
    exit 0
fi

[[ $root == "$base"/runs/g451_q_force_reuse_???????? && $SLURM_NTASKS == 4 &&
   $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 4096 ]]
cd "$root"
test "$root" = "$(pwd -P)"
mkdir claimed
printf '%s\n' "$SLURM_JOB_ID" >claimed/id
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
cmp revision.txt <(printf '%s\n' "$rev")
sha256sum --strict --status -c stage.sha256 parents.sha256
(cd "$build"; sha256sum --strict --status -c unchanged.sha256 binary.sha256)
(cd "$fixture"; sha256sum --strict --status -c inputs.sha256)
for name in ic3 ic4 ic5 ssp; do test "$name" -ef "$fixture/$name"; done
cat output_policy.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version >compiler.txt
cmp compiler.txt "$build/compiler.txt"
python3 -sB - "$origin" "$build" "$runtime" >build.log 2>&1 <<'PY'
from pathlib import Path
import shlex
import subprocess
import sys

origin, build = map(Path, sys.argv[1:3])
runtime = sys.argv[3]
codes = (origin / "make.log").read_text().splitlines()
line, = [line for line in codes if line.startswith("mpiifx ") and f" -c ../{runtime} " in line]
compile_object = shlex.split(line)
compile_object[compile_object.index("-I../patch/lagRamses")] = "-Ipatch/lagRamses"
compile_object[compile_object.index(f"../{runtime}")] = runtime
objects = build / "source/bin"
compile_object.insert(1, f"-I{objects}")
link = shlex.split((build / "link.txt").read_text().strip())
replacement = "qumond_composite_runtime.o"
assert link.count(replacement) == 1
link = [str(objects / item) if item.endswith(".o") and not Path(item).is_absolute() and item != replacement
        else item for item in link]
for command in (compile_object, link):
    print(shlex.join(command), flush=True)
    subprocess.run(command, check=True)
PY
grep -aFq RAR_QUMOND_GAS_FIELD_REUSE_V1 ramses_final3d
show provenance/tools/g451_cooling_reuse_compare.py >g451_cooling_reuse_compare.py
for mod in check_qumond_cosmo_step check_grafic_zoom_reader; do show "tests/$mod.py" >"$mod.py"; done
sha256sum job.sbatch claimed/id stage.sha256 compiler.txt build.log *.py ramses_final3d >inputs.sha256
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_COOLING_FRW_INTEGRAL=1 RAR_GLOBAL_INVENTORY=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_EVOLVE_DT=0.05
export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1 RAR_QUMOND_FFT_PRECOND=1
export RAR_QUMOND_SEQUENTIAL_SEED=1 RAR_STELLAR_BIRTH_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1
for arm in "${arms[@]}"; do
    (
        export RAR_QUMOND_REUSE_UNCHANGED_GAS=0
        if [[ $arm == *_reuse ]]; then export RAR_QUMOND_REUSE_UNCHANGED_GAS=1; fi
        cd "$arm"
        TIMEFORMAT='%R'
        { time srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --kill-on-bad-exit=1 \
             --output=rank_%t.log --error=rank_%t.log "$root/ramses_final3d" effective.nml \
             </dev/null >launcher.log 2>&1; } 2>elapsed.txt
        grep -Fq 'Run completed' rank_0.log
        grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
        if grep -Eiq 'failed to converge|did not converge|NaN/Inf detected|ERROR:|FATAL:|MPI_ABORT|nonpositive raw evolving' rank_*.log; then
            exit 1
        fi
        shopt -s nullglob
        dumps=(output_* backup_*)
        logs=(rank_*.log)
        [[ ${dumps[*]} == output_00001 && ${#logs[@]} == 4 ]]
        grep -Fxq 00001 output_00001/COMPLETE
        test "$(stat -c %s output_00001/data_00001.h5)" -le 54525952
    )
done
env -u LD_LIBRARY_PATH -u PYTHONHOME -u PYTHONPATH -u PYTHONOPTIMIZE \
    /home/kjhan/miniconda3/bin/python -sB - <<'PY' >comparison.json
from pathlib import Path
import json
import numpy as np

from check_qumond_cosmo_step import records
from g451_cooling_reuse_compare import compare_native_snapshots

def check_roster(name):
    arms = [Path(f"{name}_{arm}") for arm in ("reference", "reuse")]
    summary = compare_native_snapshots(
        [arm / "output_00001/data_00001.h5" for arm in arms], relative_roundoff=1.e-10
    )
    assert summary["step"] == 8
    control, trial = [(arm / "rank_0.log").read_text() for arm in arms]
    marker = "RAR_QUMOND_GAS_FIELD_REUSE_V1"
    assert marker not in control
    reuses = np.asarray(records(trial, marker, 3))
    publication = [np.asarray(records(log, "RAR_QUMOND_PUBLICATION_V1", 10)) for log in (control, trial)]
    np.testing.assert_array_equal(publication[0][:, :3], publication[1][:, :3])
    assert all(np.isfinite(row).all() and np.max(np.abs(row[:, 5:7])) <= 1.e-9 for row in publication)
    if name == "empty":
        assert summary["stars"] == summary["sinks"] == 0 and len(reuses)
    else:
        assert summary["stars"] > 0 and summary["sinks"] > 0
        logs = [log.read_text() for log in arms[1].glob("rank_*.log")]
        first_source = min(
            born[0] for log in logs
            for tag, width in (("RAR_STELLAR_BIRTH_V1", 13), ("RAR_SEQUENTIAL_SEED_V1", 5))
            for born in records(log, tag, width)
        )
        assert not len(reuses) or np.all(reuses[:, 0] < first_source)
        summary["first_source_step"] = int(first_source)
    for step, clock, _ in reuses:
        rows = publication[1][(publication[1][:, 0] == step) & (publication[1][:, 1] == clock)]
        assert len(rows) >= 2
        np.testing.assert_array_equal(rows[-1, 3:5], [0, 0])
        np.testing.assert_array_equal(rows[-1, 5:], rows[-2, 5:])
    summary["reused_publications"] = reuses.tolist()
    summary["elapsed_seconds"] = {arm.name: float((arm / "elapsed.txt").read_text()) for arm in arms}
    return summary

print(json.dumps({name: check_roster(name) for name in ("empty", "live")}, indent=2, allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256 stage.sha256 parents.sha256
sha256sum inputs.sha256 comparison.json {empty,live}_{reference,reuse}/{elapsed.txt,rank_*.log,output_00001/data_00001.h5} \
    >artifacts.sha256
echo G451_Q_UNCHANGED_GAS_FIELD_REUSE_VERIFIED >COMPLETE
