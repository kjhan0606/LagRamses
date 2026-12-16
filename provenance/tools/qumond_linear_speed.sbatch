#!/bin/bash
#SBATCH --job-name=rar-q-linear-speed
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_linear_speed_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_linear_speed_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
reference=${2:-c2e2fcf2d9d3fbc1e494b8b27d6503456d99f85b}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_linear_speed.sbatch")
available=$(df -B1 --output=avail "$base" | tail -1)
test "$available" -gt 2147483648
out=$base/analysis/qumond_linear_speed_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
trap 'touch FAILED' ERR
printf '%s\n%s\n' "$reference" "$rev" > revisions.txt
printf 'Frozen 290816-leaf benchmark with two solver versions and two rank counts. No integration, snapshots or backups. Temporary budget 2 GiB. Free bytes %s.\n' "$available" > storage.txt
git -C "$repo" archive "$rev" -- \
    patch/lagRamses/{qumond_composite.f90,amr_index.h} amr/mpi_mod.f90 \
    tests/{qumond_mpi_fixture,qumond_mpi_stub}.f90 provenance/tools/{qumond_mpi,paired_composite}.py | tar xf -
git -C "$repo" show "$reference:patch/lagRamses/qumond_composite.f90" > qumond_composite_reference.f90
large=$base/runs/paired_wave_cooling_1762360_1
(cd "$large"; grep -Fxq RAR_COOLING_PAIR_VERIFIED COMPLETE; sha256sum --status -c full/artifacts.sha256)
sha256sum "$large/full/artifacts.sha256" > parents.sha256
mkdir native
cp "$large/full/audit.json" native/
grep -A2 'RAR_QUMOND_PUBLICATION_V1' "$large/full/run/run.log" | tail -3 > native/publication.txt
test "$(wc -w < native/publication.txt)" = 11
ln -s "$large/full/run/entropy.bin" native/entropy.bin
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONPATH PYTHONOPTIMIZE
mpiifx --version > compiler.txt
python=/home/kjhan/miniconda3/bin/python
"$python" -Bs provenance/tools/qumond_mpi.py solve-prepare > geometry.txt
unset RAR_QUMOND_MPI_FFT
for mode in reference optimized; do
    mkdir "$mode"
    if [[ "$mode" == reference ]]; then
        module_path=../qumond_composite_reference.f90
    else
        module_path=../patch/lagRamses/qumond_composite.f90
    fi
    (
        cd "$mode"
        if [[ "$mode" == optimized && "${3:-}" == mpi_fft* ]]; then
            export RAR_QUMOND_MPI_FFT=1
            if [[ "$3" == mpi_fft_trace ]]; then export RAR_QUMOND_TRACE_FFT_STAGE=1; fi
        fi
        for file in ../gas64.*.bin ../gas64.*.json ../native; do ln -s "$file" .; done
        mpiifx -fpp -O3 -DUSE_FFTW -DNPRE=8 -I../patch/lagRamses -I/home/kjhan/local/include \
            ../amr/mpi_mod.f90 ../tests/qumond_mpi_stub.f90 "$module_path" ../tests/qumond_mpi_fixture.f90 \
            -L/home/kjhan/local/lib -lfftw3_mpi -lfftw3 -lm -o freeze
        for ranks in 1 4; do
            srun --ntasks="$ranks" --mpi=pmi2 --cpu-bind=cores ./freeze gas64 timed-fft > "gas64.$ranks.log"
        done
        "$python" -Bs ../provenance/tools/qumond_mpi.py solve-compare > report.txt
    )
done
"$python" -Bs - <<'PY' > summary.json
from pathlib import Path
import json
import numpy as np

def read(mode, ranks):
    fields, ids, durations = [], [], []
    root = Path(mode)
    for rank in range(ranks):
        prefix = root / f"gas64.{ranks}.{rank}"
        with open(str(prefix) + ".out", "rb") as handle:
            count = np.fromfile(handle, "<i4", 1).item()
            ids.extend(np.fromfile(handle, "<i4", count))
            fields.append(np.fromfile(handle, "<f8").reshape(count, 13))
        durations.append(json.loads(Path(str(prefix) + ".metrics").read_text()))
    order = np.argsort(ids)
    np.testing.assert_array_equal(np.array(ids)[order], np.arange(1, 290817))
    return np.concatenate(fields)[order], max(row["linear_seconds"] for row in durations), max(row["seconds"] for row in durations)

summary = []
for ranks in (1, 4):
    reference, old_apply, old_solve = read("reference", ranks)
    optimized, new_apply, new_solve = read("optimized", ranks)
    error = np.max(abs(optimized-reference), axis=0) / np.maximum(np.max(abs(reference),axis=0), np.finfo(float).tiny)
    if np.max(error[:7]) > 2e-13 or np.max(error[7:]) > 5e-8:
        raise ValueError(f"Changed AMR operators at {ranks} ranks: {error}")
    summary.append(dict(ranks=ranks, leaves=len(reference), frozen_relative_error=float(np.max(error[:7])),
                        solved_relative_error=float(np.max(error[7:])),
                        old_apply_seconds=old_apply, new_apply_seconds=new_apply,
                        old_two_solve_seconds=old_solve, new_two_solve_seconds=new_solve))
print(json.dumps(summary, indent=2))
PY
sha256sum --status -c parents.sha256
sha256sum job.sbatch revisions.txt compiler.txt parents.sha256 storage.txt geometry.txt summary.json \
    tests/*.f90 qumond_composite_reference.f90 patch/lagRamses/* \
    {reference,optimized}/{freeze,comparison.csv,report.txt,*.metrics,*.log} > artifacts.sha256
echo QUMOND_LINEAR_SPEED_VERIFIED > COMPLETE
