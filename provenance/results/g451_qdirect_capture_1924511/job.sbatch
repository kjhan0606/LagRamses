#!/bin/bash
#SBATCH --job-name=rar-g451-qdirect-capture
#SBATCH --partition=debug,normal,normal1,normal2
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:12:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_qdirect_capture_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_qdirect_capture_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
build=$base/builds/g451_qdirect_reader_1897171
origin=$base/builds/peak_morton_1793072
seed_archive=$base/runs/astra_sequential_seed_run_1781748
seed_test=$base/runs/g451_q_transition_Zlm22Usm
seed_checkpoint=$seed_test/l13/b/cut/output_00001
py=/home/kjhan/miniconda3/bin/python
rev=$1
root=$2
capture_rev=7d0473ed4d5c2fc72e9531afba9e21e8f9fed551
capture_base=cb937149282e3b72dd8fd0fa4abd480b9fdba1c2
[[ $# == 2 && $rev =~ ^[0-9a-f]{40}$ ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_qdirect_capture.sbatch)
git -C "$repo" merge-base --is-ancestor "$capture_rev" "$rev"
git -C "$repo" merge-base --is-ancestor "$capture_base" "$capture_rev"
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"
source_paths=(patch/lagRamses/{poisson_commons,qumond_composite_runtime,sink_particle.kjhan,backup_hdf5,restore_hdf5}.f90)
arms=(original guarded promoted forced)
verify_build(){
    (cd "$build"; grep -Fxq G451_QDIRECT_BUILT COMPLETE
     echo 'e6f09d99c805e903500d65cdf4cadf00401321b6b7e5531704f45fd254e19f8d  artifacts.sha256' | sha256sum -c --strict --status -
     sha256sum --strict --status -c artifacts.sha256 inputs.sha256 parents.sha256 binary.sha256 unchanged.sha256
     cmp source/bin/ramses_final3d "$base/runs/g451_z29_q_1913546/ramses_final3d")
    (cd "$origin"; sha256sum --strict --status -c artifacts.sha256 inputs.sha256)
}
if [[ $root == stage ]]; then
    root=$(mktemp -d "$base/runs/g451_qdirect_capture_XXXXXXXX")
    cd "$root"
    verify_build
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
    mkdir -p patch/lagRamses "${arms[@]}"
    cp "$build/source/patch/lagRamses/amr_index.h" patch/lagRamses/
    for path in "${source_paths[@]}"; do
        parent=$origin
        if [[ $path == */restore_hdf5.f90 ]]; then parent=$build; fi
        cmp "$parent/source/$path" <(git -C "$repo" show "$(cat "$parent/revision.txt"):$path")
        cp "$parent/source/$path" "$path"
    done
    for change in 6c7ba051023f6d69c27a266436f8e4abd815c87e 72b521a9d3a1a14b47e81566e388bfeb799aecb2; do
        git -C "$repo" diff --unified=1 "$change^" "$change" -- "${source_paths[@]}" >"source-$change.patch"
        test -s "source-$change.patch"
        patch --batch --fuzz=0 --no-backup-if-mismatch -p1 <"source-$change.patch"
    done
    git -C "$repo" diff --unified=1 "$capture_base^" "$capture_rev" -- "${source_paths[@]}" >source-capture.patch
    test -s source-capture.patch
    patch --batch --fuzz=0 --no-backup-if-mismatch -p1 <source-capture.patch
    # Verify the five resulting source files, including the two specific to this reader.
    show provenance/tools/g451_qdirect_capture.sha256 | sha256sum --strict -c -
    for key in ic3 ic4 ic5 ssp; do ln -s "$seed_archive/$key" "$key"; done
    for arm in "${arms[@]}"; do
        ln -s "$seed_checkpoint" "$arm/output_00001"
        if [[ $arm == forced ]]; then
            sed -e 's/^ nstepmax=8$/ nstepmax=5/; s/^ foutput=8$/ foutput=5/; s/^ ngridtot=15000$/ ngridtot=120000/' \
                -e '/^ smbh=\.true\./a\ rmerge=2.\n vrel_merge=.false.' \
                "$seed_archive/resume/effective.nml" >"$arm/effective.nml"
            expected=6f8a0c43532a31843d28295af510a58777faff1171a032ce3f2445c16f96d95b
        else
            sed 's/^ ngridtot=15000$/ ngridtot=120000/' "$seed_archive/resume/effective.nml" >"$arm/effective.nml"
            expected=aef0e1b893e462ff370c49b3212a774ea5fc3726162984b4e9dc85f4bbc92450
        fi
        echo "$expected  $arm/effective.nml" | sha256sum --strict -c -
    done
    show patch/cuRamses/hilbert.f90 >hilbert.f90
    for f in g451_q_capture_check g451_cooling_reuse_compare g451_capture_audit g451_capture_rows \
        g451_capture_restart g451_repack g451_hilbert test_g451_capture_restart test_g451_capture_rows \
        test_g451_capture_audit test_g451_q_capture_check; do show "provenance/tools/$f.py" >"$f.py"; done
    for f in check_qumond_cosmo_step check_grafic_zoom_reader; do show "tests/$f.py" >"$f.py"; done
    show patch/lagRamses/aux/validate_smbh_capture_ledger.py >validate_smbh_capture_ledger.py
    for f in g451_qbh_pair g451_live_header g451_stellar_ranks g451_qdirect_capture test_g451_qdirect_capture; do show "provenance/tools/$f.py" >"$f.py"; done
    printf '%s\n' "$rev" "$capture_rev" >revision.txt
    {
        realpath {original,guarded,promoted}/effective.nml
        echo "Three periodic gas restarts from step 4 at a=0.02012 (z=48.70) through step 8 near a=0.02025 (z=48.38)."
        echo "One output per restart at nstepmax=8, foutput=8, dummy aout=1.1."
        realpath forced/effective.nml
        echo "One enlarged-radius control through step 5 near a=0.02015 (z=48.63), foutput=5, nstepmax=5, dummy aout=1.1."
        echo "All arms use nrestart=1 noutput=1 tout=1.0d100 fbackup=1000000000. No backups."
        echo "Four dumps of at most 80 MiB each, 320 MiB total. 1 GiB with build and logs. Free bytes $free."
    } >output_policy.txt
    sha256sum "$origin/"{inputs.sha256,make.log} "$build/"{artifacts.sha256,unchanged.sha256,binary.sha256,link.txt,compiler.txt} \
        "$seed_archive/"{inputs.sha256,artifacts.sha256} "$seed_checkpoint/"{COMPLETE,data_00001.h5} >parents.sha256
    sha256sum revision.txt output_policy.txt parents.sha256 source-*.patch patch/lagRamses/* hilbert.f90 *.py */effective.nml >stage.sha256
    cat output_policy.txt
    printf 'CAPTURE_ROOT=%s\n' "$root"
    exit 0
fi

[[ $root == "$base"/runs/g451_qdirect_capture_???????? && $SLURM_NTASKS == 4 && $SLURM_CPUS_PER_TASK == 1 ]]
cd "$root"
test "$root" = "$(pwd -P)"
mkdir claimed
printf '%s\n' "$SLURM_JOB_ID" >claimed/id
trap 'printf "%s\n" "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
cmp revision.txt <(printf '%s\n' "$rev" "$capture_rev")
sha256sum --strict --status -c stage.sha256 parents.sha256
verify_build
for key in ic3 ic4 ic5 ssp; do test "$key" -ef "$seed_archive/$key"; done
(cd "$seed_archive"; awk '$2 ~ /^(ic[345]|ssp)\//' inputs.sha256 | sha256sum --strict --status -c -)
cat output_policy.txt
test "$(df -B1 --output=avail . | tail -1)" -gt 1073741824
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
env -u LD_LIBRARY_PATH -u PYTHONPATH OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$py" -sB -m unittest -v \
    test_g451_qdirect_capture test_g451_capture_restart test_g451_capture_rows test_g451_capture_audit test_g451_q_capture_check >validation.txt 2>&1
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
export RAR_COOLING_FRW_INTEGRAL=1
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
export RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
export RAR_QUMOND_FRESH_SINK=1 RAR_QUMOND_SEQUENTIAL_SEED=1 RAR_QUMOND_ZOOM_TRACER=1
export RAR_QUMOND_EVOLVE_DT=0.05 RAR_HDF5_PRESERVE_HILBERT=1 RAR_QUMOND_MPI_FFT=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
export RAR_GLOBAL_INVENTORY=1 RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_SINK_SITE_LEDGER=1
run_fixture(){
    local ranks=$1
    local binary=$2
    srun --exact --mpi=pmi2 --ntasks="$ranks" --cpus-per-task=1 --cpu-bind=cores --kill-on-bad-exit=1 \
        --output=rank_%t.log --error=rank_%t.log "$binary" effective.nml </dev/null >launcher.log 2>&1
    grep -Fq 'Run completed' rank_0.log
    grep -Fq 'FFTW3 CPU direct Poisson solver enabled' rank_0.log
    grep -Fq 'RAR_QUMOND_FFT_PRECOND_V1' rank_0.log
    shopt -s nullglob
    dumps=(output_*) backups=(backup_*)
    [[ ${#backups[@]} == 0 && ${#dumps[@]} == 2 && -f output_00002/COMPLETE ]]
    test "$(stat -c %s output_00002/data_00002.h5)" -le 83886080
    show provenance/tools/astra_check_cooling_logs.sh | bash -s -- . "$ranks"
    if grep -Eiq 'failed to converge|did not converge|NaN/Inf detected|FATAL:' rank_*.log; then return 1; fi
}
for arm in "${arms[@]}"; do
    (
        cd "$arm"
        test output_00001 -ef "$seed_checkpoint"
        binary=../ramses_final3d
        case "$arm" in
            original) binary="$build/source/bin/ramses_final3d" ;;
            promoted|forced) export RAR_QUMOND_POST_FEEDBACK_CAPTURE=1 ;;
        esac
        env | sort | grep -E '^(RAR_|PHASE0_|I_MPI_)' >runtime.txt
        run_fixture 4 "$binary"
    )
done
env -u LD_LIBRARY_PATH -u PYTHONPATH "$py" -sB g451_qdirect_capture.py >result.json
sha256sum --strict --status -c stage.sha256 parents.sha256
sha256sum claimed/id job.sbatch stage.sha256 compiler.txt build.log ramses_final3d validation.txt result.json \
    */runtime.txt */rank_*.log forced/smbh_capture_ledger_v1.jsonl */output_00002/data_00002.h5 >artifacts.sha256
echo G451_QDIRECT_CAPTURE_VERIFIED >COMPLETE
