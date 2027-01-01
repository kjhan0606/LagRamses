#!/bin/bash
#SBATCH --job-name=rar-g451-q-birth-sync
#SBATCH --partition=normal,normal1,normal2
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=2G
#SBATCH --time=00:10:00
#SBATCH --no-requeue
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g451_birth_sync_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g451_birth_sync_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=$1 variant=${2:-birth-sync}
[[ $# -le 2 && $rev =~ ^[0-9a-f]{40}$ && ( $variant == birth-sync || $variant == fft-pair ) ]]
[[ $SLURM_NTASKS == 4 && $SLURM_CPUS_PER_TASK == 1 && $SLURM_MEM_PER_CPU == 2048 ]]
show(){ git -C "$repo" show "$rev:$1"; }
cmp "$0" <(show provenance/tools/g451_birth_sync_replay.sbatch)
grep -Fq '"source_root": "/home/kjhan/BackUP/rar"' "$base/project_identity.json"

baseline=$base/builds/g451_l13_q_cooling_1915893
objects=$base/analysis/g451_cooling_reuse_1915874
objects_manifest=unchanged.sha256
prefix=g451_birth_sync
marker=G451_L13_Q_COOLING_BINARY_VERIFIED
pin=provenance/tools/g451_l13_q_cooling.sha256
native=$base/runs/g451_first_q_1914869
input=$base/runs/astra_sequential_seed_run_1781748
if [[ $variant == fft-pair ]]; then
    baseline=$base/builds/g451_l13_q_birth_sync_1916390
    objects=$base/analysis/g451_birth_sync_1916390
    objects_manifest=unchanged_objects.sha256
    prefix=g451_fft_native
    marker=G451_L13_Q_BIRTH_SYNC_BINARY_VERIFIED
    pin=provenance/tools/g451_l13_q_birth_sync.sha256
    upstream=$base/builds/peak_morton_1793072
fi
(cd "$baseline"
 grep -Fxq "$marker" COMPLETE
 sha256sum --strict --status -c <(show "$pin") parents.sha256)
(cd "$objects"; sha256sum --strict --status -c candidate.sha256)
if [[ $variant == fft-pair ]]; then
    (cd "$objects/source/bin"; sha256sum --strict --status -c "$objects/$objects_manifest")
else
    (cd "$objects"; sha256sum --strict --status -c "$objects_manifest")
fi
(cd "$native"; sha256sum --strict --status -c "$baseline/baseline.sha256")
(cd "$input"; grep -Fxq SEQUENTIAL_SEED_RESTART_VERIFIED COMPLETE; sha256sum --strict --status -c inputs.sha256)
cmp "$baseline/ramses_final3d" "$objects/source/bin/ramses_final3d"
free=$(df -B1 --output=avail "$base" | tail -1)
(( free > 2*1024**3 ))
out=$base/analysis/${prefix}_$SLURM_JOB_ID
mkdir "$out"; cd "$out"
trap 'echo "$LINENO" >FAILED' ERR
cp "$0" job.sbatch
echo "$rev" >revision.txt
sha256sum "$baseline/"{artifacts.sha256,parents.sha256,ramses_final3d} \
    "$objects/"{candidate.sha256,qumond_composite_runtime.compile,link.txt} "$objects/$objects_manifest" \
    "$objects/source/patch/lagRamses/qumond_composite_runtime.f90" \
    "$input/"{inputs.sha256,continuous/effective.nml} "$native/runtime.sh" >parents.sha256

mkdir -p source/bin source/patch/lagRamses baseline reused
cp "$objects/source/bin/"*.{o,mod} source/bin/
cp "$objects/source/patch/lagRamses/"{qumond_composite_runtime.f90,amr_index.h} source/patch/lagRamses/
(cd "$objects/source/bin"; sha256sum *.o *.mod) >baseline_objects.sha256
modified=(qumond_composite_runtime)
patch=birth_sync.patch
if [[ $variant == fft-pair ]]; then
    modified=(qumond_composite qumond_composite_runtime)
    patch=g451_fft_pair_native.patch
    show "provenance/tools/$patch" >"$patch"
    cmp "$upstream/source/bin/qumond_composite.o" "$objects/source/bin/qumond_composite.o"
    cp "$upstream/source/patch/lagRamses/qumond_composite.f90" source/patch/lagRamses/
    rg -N '^mpiifx .* -c ../patch/lagRamses/qumond_composite[.]f90 -o qumond_composite[.]o$' \
        "$upstream/make.log" >qumond_composite.compile
    [[ $(wc -l <qumond_composite.compile) == 1 ]]
    sha256sum "$upstream/"{artifacts.sha256,make.log,source/patch/lagRamses/qumond_composite.f90} >>parents.sha256
    sha256sum --strict --status -c <<'HASHES'
6203b508c446c32a4d36482fc2f7248e454ff5386d19eb76d01e6ce7b5b4cac1  source/patch/lagRamses/qumond_composite.f90
e86b45f7e220762db952806df1879262e793706897ceedcd289cf3f460997e9b  source/patch/lagRamses/qumond_composite_runtime.f90
HASHES
else
    git -C "$repo" diff "$rev^" "$rev" -- patch/lagRamses/qumond_composite_runtime.f90 >"$patch"
fi
excluded=$(IFS='|'; echo "${modified[*]}")
awk -v excluded="$excluded" '$2 !~ "^(" excluded ")[.](o|mod)$"' baseline_objects.sha256 >unchanged_objects.sha256
(cd source/bin; sha256sum --strict --status -c "$out/baseline_objects.sha256")
test -s "$patch"
(cd source; git apply --check "../$patch"; git apply "../$patch")

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
mpiifx --version >compiler.txt
cmp compiler.txt "$objects/compiler.txt"
cp "$objects/"{qumond_composite_runtime.compile,link.txt} .
read -ra link <link.txt
(
    cd source/bin
    for name in "${modified[@]}"; do
        read -ra compile <"../../$name.compile"
        "${compile[@]}" || exit 1
    done
    "${link[@]}"
) >build.log 2>&1 || { cat build.log >&2; exit 1; }
(cd source/bin; sha256sum --strict --status -c "$out/unchanged_objects.sha256")
candidates=(source/bin/ramses_final3d)
for name in "${modified[@]}"; do
    candidates+=(source/bin/"$name".{o,mod} source/patch/lagRamses/"$name.f90")
done
sha256sum "${candidates[@]}" >candidate.sha256

show tests/check_grafic_zoom_reader.py >check_grafic_zoom_reader.py
show tests/check_qumond_cosmo_step.py >check_qumond_cosmo_step.py
show provenance/tools/g451_cooling_reuse_compare.py >g451_cooling_reuse_compare.py
cp "$native/runtime.sh" .
ln -s "$input/"{ic3,ic4,ic5,ssp} .
for arm in baseline reused; do
    ln -s "$input/ssp" "$arm/"
    sed -e 's/^ ngridtot=15000$/ ngridtot=120000/' -e 's/^ foutput=4$/ foutput=8/' \
        "$input/continuous/effective.nml" >"$arm/effective.nml"
    for key in cosmo=.true. hydro=.true. pic=.true. use_mond=.true. poisson=.true. use_fftw=.true. \
        cooling=.true. metal=.true. sink=.true. agn=.true. sink_AGN=.true. smbh=.true. rt=.false. \
        dust_mass_enabled=.false. abort_on_mg_nonconvergence=.true. nrestart=0 nstepmax=8 \
        ngridtot=120000 noutput=1 aout=1.1 tout=1.0d100 foutput=8 fbackup=1000000000; do
        test "$(sed 's/^[[:space:]]*//' "$arm/effective.nml" | grep -Fxc "$key")" = 1
    done
done
cmp baseline/effective.nml reused/effective.nml
for level in 3 4 5; do
    test "baseline/../ic$level" -ef "$input/ic$level"
    grep -Fq "'../ic$level'" baseline/effective.nml
done
cat >policy.txt <<EOF
Four MPI ranks. Identical eight-step QUMOND stellar and sink tests.
Verified baseline and ${#modified[@]} recompiled QUMOND objects for $variant.
Effective namelists $out/baseline/effective.nml and $out/reused/effective.nml.
noutput=1 at aout=1.1 and tout=1e100. One native dump per arm through foutput=8.
Estimated 52 MiB per dump and zero backups. Available bytes $free.
EOF
sha256sum baseline/effective.nml reused/effective.nml >namelists.sha256
model=q
source runtime.sh
unset RAR_QUMOND_SECANT_GUESS
if [[ $variant == fft-pair ]]; then export RAR_QUMOND_GMRES_PROFILE=1; fi
export RAR_QUMOND_EVOLVE_DT=0.05 RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.03125 RAR_NATIVE_SINK_CLOUD_WIDTH=0.03125
export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1
export RAR_AGN_COMMIT_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_SINK_SITE_LEDGER=1
env | grep -E '^(RAR_|PHASE0_|I_MPI_|OMP_|MKL_)' | LC_ALL=C sort >runtime.txt
cat policy.txt
for arm in baseline reused; do
    (
        cd "$arm"
        binary=$baseline/ramses_final3d
        if [[ $arm == reused ]]; then binary=$out/source/bin/ramses_final3d; fi
        srun --mpi=pmi2 --kill-on-bad-exit=1 --cpu-bind=cores --distribution=block:block \
            --output=rank_%t.log --error=rank_%t.log "$binary" effective.nml </dev/null >launcher.log 2>&1
        shopt -s nullglob
        dumps=(output_*); backups=(backup_*); logs=(rank_*.log)
        [[ ${dumps[*]} == output_00001 && ${#backups[@]} == 0 && ${#logs[@]} == 4 ]]
        test ! -L output_00001 && test -s output_00001/data_00001.h5
        grep -Fxq 00001 output_00001/COMPLETE
        grep -Fq 'Run completed' rank_0.log
        grep -Fq RAR_QUMOND_FFT_PRECOND_V1 rank_0.log
        if grep -Eiq 'failed to converge|did not converge|NaN/Inf detected|ERROR:|FATAL:|MPI_ABORT|neg_cells= *[1-9]|godunov[+]sync lev=' rank_*.log; then exit 1; fi
    )
done
env -u LD_LIBRARY_PATH -u PYTHONHOME -u PYTHONPATH -u PYTHONOPTIMIZE \
    /home/kjhan/miniconda3/bin/python -sB - "$variant" <<'PY' >result.json
import json
from pathlib import Path
import re
import sys

import numpy as np

from check_qumond_cosmo_step import records
from g451_cooling_reuse_compare import compare, compare_native_snapshots

if sys.argv[1] == "birth-sync":
    result = compare(Path("."))
    del result["avoided_whole_box_reductions_per_arm"]
else:
    arms = ("baseline", "reused")
    logs = [(Path(arm) / "rank_0.log").read_text() for arm in arms]
    result = compare_native_snapshots(
        tuple(Path(arm) / "output_00001/data_00001.h5" for arm in arms), relative_roundoff=2.e-12)
    if result["step"] != 8 or min(result["stars"], result["sinks"]) <= 0:
        raise ValueError("Expected evolved stellar and black-hole populations in both runs")
    ledger = [records(log, "RAR_QUMOND_PUBLICATION_V1", 10) for log in logs]
    np.testing.assert_array_equal(ledger[0][:, :5], ledger[1][:, :5])
    if not len(ledger[0]) or any(not np.isfinite(a).all() or np.max(a[:, 5:7]) > 1.e-9 for a in ledger):
        raise ValueError("Missing or nonconvergent gravity publications")
    ticks = [[float(value) for value in re.findall(
        r"Time elapsed since last coarse step:\s+([0-9.]+)", log)] for log in logs]
    if any(len(values) != 8 for values in ticks):
        raise ValueError("Expected eight timed coarse steps")
    setups = re.findall(r"^RAR_QUMOND_FFT_SETUP_V1\s+\d+\s+(\S+)$", logs[1], re.MULTILINE)
    if len(setups) != len(ledger[1]):
        raise ValueError(f"Expected one FFT setup for each native publication, found {len(setups)}")
    result.update(publications=len(ledger[1]), shared_fft_setups=len(setups),
                  shared_fft_setup_seconds=sum(map(float, setups)),
                  maximum_relative_solver_residual=max(float(np.max(a[:, 5:7])) for a in ledger),
                  coarse_step_seconds=dict(zip(arms, ticks, strict=True)))
markers = ("RAR_STELLAR_BIRTH_V1", "RAR_STELLAR_COMMIT_V1", "RAR_AGN_COMMIT_V1",
           "RAR_NATIVE_SINK_ACCRETION_V1", "RAR_QUMOND_SOURCE_GENERATION_V1")
counts = dict.fromkeys(markers, 0)
for rank in range(4):
    logs = [(Path(arm) / f"rank_{rank}.log").read_text().splitlines() for arm in ("baseline", "reused")]
    for marker in markers:
        original, candidate = ([line for line in log if line.strip().startswith(marker)] for log in logs)
        if original != candidate:
            raise ValueError(f"Rank {rank} changed the {marker} ledger")
        counts[marker] += len(original)
if any(value == 0 for value in counts.values()):
    raise ValueError(f"The test did not exercise every physical ledger: {counts}")
result["verified_ledger_records"] = counts
print(json.dumps(result, indent=2, allow_nan=False))
PY
sha256sum --strict --status -c namelists.sha256 parents.sha256 candidate.sha256
sha256sum baseline/output_00001/* reused/output_00001/* >snapshots.sha256
du -sb baseline/output_00001 reused/output_00001 >cleanup.txt
rm -r -- "$out/baseline/output_00001" "$out/reused/output_00001"
test ! -e baseline/output_00001 && test ! -e reused/output_00001
sha256sum job.sbatch revision.txt policy.txt parents.sha256 "$patch" compiler.txt *.compile \
    link.txt runtime.sh runtime.txt candidate.sha256 baseline_objects.sha256 unchanged_objects.sha256 \
    namelists.sha256 check_*.py g451_cooling_reuse_compare.py \
    {baseline,reused}/{effective.nml,rank_*.log} result.json snapshots.sha256 cleanup.txt >artifacts.sha256
if [[ $variant == fft-pair ]]; then
    echo G451_QUMOND_FFT_PAIR_NATIVE_VERIFIED >COMPLETE
else
    echo G451_QUMOND_BIRTH_SYNC_VERIFIED >COMPLETE
fi
