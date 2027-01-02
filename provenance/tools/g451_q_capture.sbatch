#!/bin/bash
#SBATCH --job-name=rar-g451-q-capture
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_capture_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_q_capture_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/analysis/g451_birth_sync_1916390
release=$base/builds/g451_l13_q_birth_sync_1916390
origin=$base/builds/peak_morton_1793072
fixture=$base/runs/qumond_mpi_stellar_1763394
seed_archive=$base/runs/astra_sequential_seed_run_1781748
seed_test=$base/runs/g451_q_transition_Zlm22Usm
seed_checkpoint=$seed_test/l13/b/cut/output_00001
py=/home/kjhan/miniconda3/bin/python
rev=$1
capture_rev=$2
root=$3
capture_base=cb937149282e3b72dd8fd0fa4abd480b9fdba1c2
[[ $# == 3 && $rev =~ ^[0-9a-f]{40}$ && $capture_rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_q_capture.sbatch)
git -C "$repo" merge-base --is-ancestor "$capture_rev" "$rev"
git -C "$repo" merge-base --is-ancestor "$capture_base" "$capture_rev"
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
source_paths=(patch/lagRamses/{poisson_commons,qumond_composite_runtime,sink_particle.kjhan,backup_hdf5,restore_hdf5}.f90)
arms=(separated serial continuous resume)

if [[ $root == stage ]]; then
    root=$(mktemp -d "$base/runs/g451_q_capture_XXXXXXXX")
    cd "$root"
    (cd "$origin"; sha256sum --strict --status -c inputs.sha256)
    (cd "$release"; sha256sum --strict --status -c <(show provenance/tools/g451_l13_q_birth_sync.sha256) parents.sha256)
    (cd "$build"; grep -Fxq G451_QUMOND_BIRTH_SYNC_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 candidate.sha256
     cmp source/bin/ramses_final3d "$release/ramses_final3d"
     cd source/bin; sha256sum --strict --status -c "$build/unchanged_objects.sha256")
    (cd "$fixture"; grep -Fxq RAR_QUMOND_MPI_SINK_VERIFIED COMPLETE
     sha256sum --strict --status -c parents.sha256
     awk '$2=="ranks_4/run/ic_sink" || $2=="ranks_4/run/effective.nml"' artifacts.sha256 |
         sha256sum --strict --status -c -)
    (cd "$seed_archive"; grep -Fxq SEQUENTIAL_SEED_RESTART_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256
     awk '$2 ~ /^(ic[345]|ssp)\//' inputs.sha256 | sha256sum --strict --status -c -
     for key in ic3 ic4 ic5 ssp; do test "$key" -ef "$seed_test/l13/b/$key"; done)
    # Only use the matched step-4 state. The later step-8 restart comparison is independent.
    (cd "$seed_test"; grep -Fxq 1919507 claimed/id
     sha256sum --strict --status -c inputs.sha256 stage.sha256 parents.sha256
     grep -Fq 'Run completed' l13/b/cut/rank_0.log
     cmp snapshots.sha256 <(show provenance/results/g451_q_transition_1919507/snapshots.sha256)
     grep -F '  l13/b/cut/output_00001/data_00001.h5' snapshots.sha256 | sha256sum --strict --status -c -)
    free=$(df -B1 --output=avail . | tail -1)
    ((free > 1024**3))
    mkdir -p patch/lagRamses seeded/run "${arms[@]}"
    for path in patch/lagRamses/amr_index.h "${source_paths[@]}"; do cp "$origin/source/$path" "$path"; done
    cp "$build/source/patch/lagRamses/qumond_composite_runtime.f90" patch/lagRamses/
    for change in 6c7ba051023f6d69c27a266436f8e4abd815c87e 72b521a9d3a1a14b47e81566e388bfeb799aecb2; do
        git -C "$repo" diff --unified=1 "$change^" "$change" -- "${source_paths[@]}" >"source-$change.patch"
        test -s "source-$change.patch"
        patch --batch --fuzz=0 -p1 <"source-$change.patch"
    done
    git -C "$repo" diff --unified=1 "$capture_base^" "$capture_rev" -- "${source_paths[@]}" >source-capture.patch
    test -s source-capture.patch
    patch --batch --fuzz=0 -p1 <source-capture.patch
    for key in ic3 ic4 ic5 ssp; do ln -s "$fixture/ranks_4/$key" "$key"; done
    for arm in "${arms[@]}"; do
        step=1; interval=1000000000; restart=0
        case "$arm" in
            continuous) step=4; interval=2 ;;
            resume) step=4; interval=4; restart=1 ;;
        esac
        sed -e "s/^ nstepmax=8$/ nstepmax=$step/" -e "s/^ foutput=1000000000$/ foutput=$interval/" \
            -e "s/^ nrestart=0$/ nrestart=$restart/" -e '/^ smbh=\.true\./a\ rmerge=1.\n vrel_merge=.true.' \
            -e "/^ outformat='hdf5'$/a\\ informat='hdf5'" "$fixture/ranks_4/run/effective.nml" >"$arm/effective.nml"
        for entry in "informat='hdf5'" "outformat='hdf5'" "nstepmax=$step" "foutput=$interval" "nrestart=$restart" 'noutput=1' 'aout=1.1' \
            'tout=1.0d100' 'fbackup=1000000000' 'use_mond=.true.' 'cosmo=.true.' 'hydro=.true.' \
            'sink_AGN=.true.' 'spin_bh=.false.' 'rmerge=1.' 'vrel_merge=.true.' 'create_sinks=.false.'; do
            grep -Fxq " $entry" "$arm/effective.nml"
        done
    done
    cp "$fixture/ranks_4/run/ic_sink" separated/ic_sink
    "$py" -sB - <<'PY'
from pathlib import Path

first, second = [line.split() for line in Path("separated/ic_sink").read_text().splitlines()]
assert len(first) == len(second) == 12 and 0 < float(first[0]) < float(second[0])
second[1:7] = [str(float(first[1])+0.015625), *first[2:5], str(float(first[5])+0.00003125), first[6]]
Path("continuous/ic_sink").write_text(" ".join(first)+"\n"+" ".join(second)+"\n")
PY
    cp continuous/ic_sink serial/ic_sink
    for key in ic3 ic4 ic5 ssp; do ln -s "$seed_archive/$key" "seeded/$key"; done
    # Keep this input usable if the old comparison cleans up its own temporary dumps.
    mkdir seeded/input
    cp "$seed_checkpoint/"{COMPLETE,data_00001.h5,info_00001.txt,header_00001.txt} seeded/input/
    cmp "$seed_checkpoint/data_00001.h5" seeded/input/data_00001.h5
    ln -s ../input seeded/run/output_00001
    # This control puts the archived pair inside the test capture radius.
    # The normal G451 pair uses the velocity criterion as well.
    sed -e 's/^ nstepmax=8$/ nstepmax=5/; s/^ foutput=8$/ foutput=5/; s/^ ngridtot=15000$/ ngridtot=120000/' \
        -e '/^ smbh=\.true\./a\ rmerge=2.\n vrel_merge=.false.' \
        "$seed_archive/resume/effective.nml" >seeded/run/effective.nml
    for entry in 'informat="hdf5"' "outformat='hdf5'" 'ngridtot=120000' 'nrestart=1' 'nstepmax=5' 'foutput=5' 'noutput=1' 'aout=1.1' 'tout=1.0d100' \
        'fbackup=1000000000' 'use_mond=.true.' 'cosmo=.true.' 'hydro=.true.' 'rar_composite_birth=.true.' \
        'sink_AGN=.true.' 'spin_bh=.false.' 'rmerge=2.' 'vrel_merge=.false.' 'create_sinks=.true.'; do
        grep -Fxq " $entry" seeded/run/effective.nml
    done
    show patch/cuRamses/hilbert.f90 >hilbert.f90
    for f in g451_q_capture_check g451_cooling_reuse_compare g451_capture_audit g451_capture_rows \
        g451_capture_restart g451_repack g451_hilbert test_g451_capture_restart test_g451_capture_rows \
        test_g451_capture_audit test_g451_q_capture_check; do show "provenance/tools/$f.py" >"$f.py"; done
    for f in check_qumond_cosmo_step check_grafic_zoom_reader; do show "tests/$f.py" >"$f.py"; done
    show patch/lagRamses/aux/validate_smbh_capture_ledger.py >validate_smbh_capture_ledger.py
    "$py" -sB - <<'PYSEED'
import h5py
from pathlib import Path
from g451_q_capture_check import check_seed_input, output

with h5py.File(output(Path("seeded/run"), 1)) as parent:
    check_seed_input(parent)
PYSEED
    printf '%s\n' "$rev" "$capture_rev" >revision.txt
    {
        realpath {separated,serial,continuous,resume}/effective.nml
        echo "One step for the separated control on four ranks and for the close pair on one rank. No dumps."
        echo "Four-rank close pair through step 4, with two dumps at steps 2 and 4 and a restart from step 2."
        echo "The restart writes one step-4 dump. Plan for up to 80 MiB per dump, about 240 MiB total."
        echo "The step-2 and step-4 dumps are near a=0.4 (z=1.5), with exact epochs set by the timestep bound."
        realpath seeded/run/effective.nml
        echo "One step from the archived two-tracer QUMOND checkpoint at a=0.02012 (z=48.70)."
        echo "One step-5 dump near a=0.02015 (z=48.6), up to 80 MiB. All four dumps total up to 320 MiB."
        echo "One unreachable a=1.1 output and no backups in each effective deck."
        echo "Staging free space $free bytes. Build, logs and output allowance 1 GiB."
    } >output_policy.txt
    sha256sum "$origin/"{inputs.sha256,make.log} "$build/"{artifacts.sha256,unchanged_objects.sha256,candidate.sha256,link.txt,compiler.txt} \
        "$fixture/"{parents.sha256,artifacts.sha256,ranks_4/run/ic_sink,ranks_4/run/effective.nml} \
        "$seed_archive/"{artifacts.sha256,inputs.sha256,resume/effective.nml} seeded/input/* \
        >parents.sha256
    sha256sum revision.txt output_policy.txt parents.sha256 source-*.patch patch/lagRamses/* hilbert.f90 *.py \
        */effective.nml seeded/run/effective.nml {separated,serial,continuous}/ic_sink >stage.sha256
    cat output_policy.txt
    printf 'CAPTURE_ROOT=%s\n' "$root"
    exit 0
fi

[[ $root == "$base"/runs/g451_q_capture_???????? && $SLURM_NTASKS == 4 && $SLURM_CPUS_PER_TASK == 1 ]]
cd "$root"
test "$root" = "$(pwd -P)"
mkdir claimed
printf '%s\n' "$SLURM_JOB_ID" >claimed/id
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
cmp revision.txt <(printf '%s\n' "$rev" "$capture_rev")
sha256sum --strict --status -c stage.sha256 parents.sha256
(cd "$build"; sha256sum --strict --status -c candidate.sha256
 cd source/bin; sha256sum --strict --status -c "$build/unchanged_objects.sha256")
for key in ic3 ic4 ic5 ssp; do
    test "$key" -ef "$fixture/ranks_4/$key"
    test "seeded/$key" -ef "$seed_archive/$key"
done
test seeded/run/output_00001 -ef seeded/input
(cd "$seed_archive"; awk '$2 ~ /^(ic[345]|ssp)\//' inputs.sha256 | sha256sum --strict --status -c -)
cat output_policy.txt
test "$(df -B1 --output=avail . | tail -1)" -gt 1073741824
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
env -u LD_LIBRARY_PATH -u PYTHONPATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$py" -sB -m unittest -v \
    test_g451_capture_restart test_g451_capture_rows test_g451_capture_audit test_g451_q_capture_check >validation.txt 2>&1
mpiifx --version >compiler.txt
cmp compiler.txt "$build/compiler.txt"
python3 -sB - "$origin" "$build" "${source_paths[@]}" >build.log 2>&1 <<'PY'
from pathlib import Path
import shlex
import subprocess
import sys

origin, build = map(Path, sys.argv[1:3])
paths = sys.argv[3:]
objects = build / "source/bin"
log = (origin / "make.log").read_text().splitlines()
replacement = {Path(path).stem+".o" for path in paths}
for path in paths:
    line, = [row for row in log if row.startswith("mpiifx ") and f" -c ../{path} " in row]
    command = shlex.split(line)
    command[command.index("-I../patch/lagRamses")] = "-Ipatch/lagRamses"
    command[command.index("../"+path)] = path
    command[1:1] = ["-I.", f"-I{objects}"]
    print(shlex.join(command), flush=True)
    subprocess.run(command, check=True)
link = shlex.split((build / "link.txt").read_text().strip())
assert all(link.count(name) == 1 for name in replacement)
link = [str(objects / item) if item.endswith(".o") and item not in replacement and not Path(item).is_absolute()
        else item for item in link]
print(shlex.join(link), flush=True)
subprocess.run(link, check=True)
PY
grep -aFq RAR_QUMOND_CAPTURE_V1 ramses_final3d
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_FFT_PRECOND=1
export RAR_QUMOND_POST_FEEDBACK_CAPTURE=1 RAR_QUMOND_EVOLVE_DT=0.00025 RAR_COOLING_FRW_INTEGRAL=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.125
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
env | sort | grep -E '^(RAR_|PHASE0_|I_MPI_)' >runtime.txt
run_fixture(){
    local ranks=$1
    local binary=$2
    srun --exact --mpi=pmi2 --ntasks="$ranks" --cpus-per-task=1 --cpu-bind=cores --kill-on-bad-exit=1 \
        --output=rank_%t.log --error=rank_%t.log "$binary" effective.nml </dev/null >launcher.log 2>&1
    grep -Fq 'Run completed' rank_0.log
    test -z "$(find . -maxdepth 1 -type d -name 'backup_*' -print -quit)"
    show provenance/tools/astra_check_cooling_logs.sh | bash -s -- . "$ranks"
    if grep -Eiq 'failed to converge|did not converge|NaN/Inf detected|FATAL:' rank_*.log; then return 1; fi
}
for arm in "${arms[@]}"; do
    (
        cd "$arm"
        ranks=4; dumps=0
        case "$arm" in
            serial) ranks=1 ;;
            continuous) dumps=2 ;;
            resume)
                dumps=1
                ln -s ../continuous/output_00001 .
                export RAR_HDF5_PRESERVE_HILBERT=1
                ;;
        esac
        run_fixture "$ranks" ../ramses_final3d
        test "$(find . -maxdepth 1 -type d -name 'output_*' | wc -l)" -eq "$dumps"
    )
done
(
    cd seeded/run
    export RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_SEQUENTIAL_SEED=1 RAR_QUMOND_ZOOM_TRACER=1
    export RAR_QUMOND_EVOLVE_DT=0.05 RAR_HDF5_PRESERVE_HILBERT=1 RAR_QUMOND_MPI_FFT=1
    export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
    export RAR_GLOBAL_INVENTORY=1 RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_SINK_SITE_LEDGER=1
    export PHASE0_YIELD_TABLE="$seed_archive/ssp/phase0_yields.dat"
    export PHASE0_SNIA_RUNTIME_CONTRACT="$seed_archive/ssp/snia_effective_ssp_runtime.nml"
    env | sort | grep -E '^(RAR_|PHASE0_|I_MPI_)' >runtime.txt
    run_fixture 4 ../../ramses_final3d
    test "$(find . -maxdepth 1 -type d -name 'output_*' | wc -l)" -eq 1
)
env -u LD_LIBRARY_PATH -u PYTHONPATH "$py" -sB g451_capture_restart.py >result.json
test "$(du -sb . | cut -f1)" -lt 1073741824
sha256sum --strict --status -c stage.sha256 parents.sha256
sha256sum claimed/id job.sbatch stage.sha256 compiler.txt build.log ramses_final3d runtime.txt validation.txt result.json \
    */rank_*.log serial/smbh_capture_ledger_v1.jsonl continuous/smbh_capture_ledger_v1.jsonl \
    continuous/output_*/data_*.h5 resume/output_00002/data_00002.h5 seeded/run/rank_*.log \
    seeded/run/{runtime.txt,smbh_capture_ledger_v1.jsonl,output_00002/data_00002.h5} >artifacts.sha256
echo G451_QUMOND_CAPTURE_ALIGNED_RESTART_VERIFIED >COMPLETE
