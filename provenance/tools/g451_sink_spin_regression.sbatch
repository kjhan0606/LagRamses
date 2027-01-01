#!/bin/bash
#SBATCH --job-name=rar-g451-sink-spin
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:15:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_sink_spin_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_sink_spin_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g434_sink_append_1766870
source=$base/runs/g434_sink_merge_audit_1766890
archive=$source/r1_old
fix=6c7ba051023f6d69c27a266436f8e4abd815c87e
rev=$1
root=$2
[[ $# == 2 && $rev =~ ^[0-9a-f]{40}$ ]]
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/g451_sink_spin_regression.sbatch")
git -C "$repo" merge-base --is-ancestor "$fix" "$rev"
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 1024**3 ))

if [[ $root == stage ]]; then
    root=$(mktemp -d "$base/runs/g451_sink_spin_XXXXXXXX")
    cd "$root"
    (cd "$build"; grep -Fxq SINK_APPEND_BUILD_AND_UNIT_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
    (cd "$source"; grep -Fxq SINK_TREE_MERGER_FIXTURE_VERIFIED_NOT_PRODUCTION COMPLETE
     sha256sum --strict --status -c inputs.sha256 artifacts.sha256)
    printf '%s  %s\n' \
        f071b8a69661edd38d3148d3e7d070be7b2e0747861e9b0587e6b6c2cbdf2373 "$archive/sink_log.csv" \
        80c525c35ec66f92cc64a7f7cb90d503ecb7a361a9b778f02937c8bfd8c638ab "$archive/smbh_capture_ledger_v1.jsonl" |
        sha256sum --strict --status -c -
    mkdir -p patch/lagRamses reference run
    cp "$build/patch/lagRamses/"{amr_index.h,sink_particle.kjhan.f90} patch/lagRamses/
    git -C "$repo" diff "$fix^" "$fix" -- patch/lagRamses/sink_particle.kjhan.f90 >spin.patch
    test -s spin.patch
    patch --batch --fuzz=0 -p1 <spin.patch
    cp "$archive/"{effective.nml,ic_sink} run/
    cp run/{effective.nml,ic_sink} reference/
    for name in ic3 ic4 ssp; do ln -s "$source/$name" "$name"; done
    for entry in 'nstepmax=0' 'noutput=1' 'aout=1.1' 'tout=1.0d100' \
        'foutput=1000000000' 'fbackup=1000000000'; do
        grep -Fxq " $entry" run/effective.nml
    done
    printf '%s\n' "$rev" >revision.txt
    {
        realpath {reference,run}/effective.nml
        echo "CDM+gas regression for the archived two-body zero-angular-momentum merger."
        echo "The archived and corrected executables run in parallel on one rank and 4 GiB each."
        echo "Only the sink Fortran object is replaced. The run checks the initial update."
        echo "The a=1.1 output is unreachable. Expected snapshots and backups are zero."
        echo "Staging free bytes $free. Build and log allowance 1 GiB."
    } >output_policy.txt
    sha256sum "$build/"{build.log,compiler.txt,artifacts.sha256,inputs.sha256} "$source/inputs.sha256" \
        "$archive/"{effective.nml,ic_sink,sink_log.csv,smbh_capture_ledger_v1.jsonl} >parents.sha256
    sha256sum revision.txt parents.sha256 output_policy.txt spin.patch patch/lagRamses/* \
        {reference,run}/{effective.nml,ic_sink} >stage.sha256
    cat output_policy.txt
    printf 'SPIN_REGRESSION_ROOT=%s\n' "$root"
    exit 0
fi

[[ $root == "$base"/runs/g451_sink_spin_???????? && $SLURM_NTASKS == 2 &&
   $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 4096 ]]
cd "$root"
test "$root" = "$(pwd -P)"
mkdir claimed
printf '%s\n' "$SLURM_JOB_ID" >claimed/id
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
cmp revision.txt <(printf '%s\n' "$rev")
sha256sum --strict --status -c stage.sha256 parents.sha256
(cd "$build"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
(cd "$source"; sha256sum --strict --status -c inputs.sha256)
cat output_policy.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mpiifx --version >compiler.txt
cmp compiler.txt "$build/compiler.txt"
python3 -sB - "$build" >build.log 2>&1 <<'PY'
from pathlib import Path
import shlex
import subprocess
import sys

build = Path(sys.argv[1])
commands = [shlex.split(line) for line in (build / "build.log").read_text().splitlines()
            if line.startswith("mpiifx ")]
compile_object, = [args for args in commands if "patch/lagRamses/sink_particle.kjhan.f90" in args]
link, = [args for args in commands if "ramses_final3d" in args]
replacement = "sink_particle.kjhan.o"
assert link.count(replacement) == 1
link = [str(build / arg) if arg.endswith(".o") and not Path(arg).is_absolute() and arg != replacement
        else arg for arg in link]
for command in (compile_object, link):
    print(shlex.join(command), flush=True)
    subprocess.run(command, check=True)
PY
export I_MPI_FABRICS=shm:ofi I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_GLOBAL_INVENTORY=1
export RAR_SINK_POSITION_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
export RAR_SINK_TREE_AUDIT=1 RAR_SINK_TREE_APPEND_REBUILD=0
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
workers=()
for arm in reference run; do
    (
        cd "$arm"
        binary=$root/ramses_final3d
        if [[ $arm == reference ]]; then binary=$build/ramses_final3d; fi
        srun --exact --ntasks=1 --cpus-per-task=1 --mpi=pmi2 --cpu-bind=cores --kill-on-bad-exit=1 \
            "$binary" effective.nml </dev/null >run.log 2>&1
        grep -Fq 'Sink IC loaded: added=2' run.log
        grep -Eq 'Found +1 groups from +2' run.log
        grep -Fq 'FFT direct solve DONE' run.log
        grep -Fq 'Run completed' run.log
        if grep -Eiq 'failed to converge|did not converge|NaN/Inf detected|ERROR:|FATAL:|MPI_ABORT' run.log; then exit 1; fi
        test -z "$(find . -maxdepth 1 -type d \( -name 'output_*' -o -name 'backup_*' \) -print -quit)"
        cmp "$archive/smbh_capture_ledger_v1.jsonl" smbh_capture_ledger_v1.jsonl
    ) &
    workers+=("$!")
done
failed=0
for worker in "${workers[@]}"; do
    if ! wait "$worker"; then failed=1; fi
done
test "$failed" -eq 0
cmp "$archive/sink_log.csv" reference/sink_log.csv
python3 -sB - <<'PY' >comparison.json
import csv
import json
import math
from pathlib import Path

with Path("reference/sink_log.csv").open() as stream:
    before, = csv.reader(stream)
with Path("run/sink_log.csv").open() as stream:
    after, = csv.reader(stream)
assert len(before) == len(after) == 10
old_spin, new_spin = float(before[-1]), float(after[-1])
assert math.isnan(old_spin) and new_spin == 0.
assert before[:9] == after[:9] and int(after[3]) == 1
print(json.dumps(dict(step=int(after[0]), surviving_id=int(after[3]), mass_msun=float(after[4]),
                      reference_spin="NaN", fixed_spin=new_spin, mpi_ranks=1), indent=2))
PY
sha256sum --strict --status -c stage.sha256 parents.sha256
sha256sum job.sbatch claimed/id stage.sha256 compiler.txt build.log ramses_final3d \
    {reference,run}/{run.log,sink_log.csv,smbh_capture_ledger_v1.jsonl} comparison.json >artifacts.sha256
echo G451_SINK_ZERO_ORBIT_SPIN_VERIFIED >COMPLETE
