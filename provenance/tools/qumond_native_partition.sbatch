#!/bin/bash
#SBATCH --job-name=rar-q-native-mpi
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_native_partition_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_native_partition_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_native_partition.sbatch")
available=$(df -B1 --output=avail "$base" | tail -1)
test "$available" -gt 536870912
out=$base/analysis/qumond_native_partition_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
old=$base/builds/paired_fft_1760792
parent=$base/runs/paired_wave_cooling_1762360_1
(cd "$old"; grep -Fxq FFT_BUILD_VERIFIED COMPLETE; sha256sum --status -c inputs.sha256)
(cd "$parent"
 grep -Fxq RAR_COOLING_PAIR_VERIFIED COMPLETE
 sha256sum --status -c inputs.sha256 gate/artifacts.sha256)
sha256sum "$old/inputs.sha256" "$parent/inputs.sha256" "$parent/gate/artifacts.sha256" > parents.sha256
git -C "$repo" archive "$rev" -- patch/lagRamses/{amr_index.h,qumond_composite.f90,qumond_native_partition.f90,qumond_composite_clouds.f90} \
    tests/qumond_native_partition_check.f90 amr/mpi_mod.f90 | tar xf -
cp "$old/source/patch/cuRamses/adaptive_loop.jaehyun.f90" adaptive_loop.original.f90
cmp adaptive_loop.original.f90 <(git -C "$repo" show "$rev:patch/cuRamses/adaptive_loop.jaehyun.f90")
for n in 1 3 4; do
    mkdir -p "ranks_$n/run"
    for lev in 6 7; do ln -s "../ic$lev" "ranks_$n/ic$lev"; done
    sed -e 's/nstepmax=2/nstepmax=0/' -e 's/use_mond=.true./use_mond=.false./' \
        "$parent/gate/run/effective.nml" > "ranks_$n/run/effective.nml"
done
printf 'Frozen initialized AMR gas hierarchy. One dummy output at a=1.1 beyond startup, tout=1e100 and both periodic intervals 1e9. No time integration, snapshots or backups. Temporary budget 512 MiB. Available bytes %s. Effective inputs %s/ranks_{1,3,4}/run/effective.nml.\n' \
    "$available" "$out" > storage.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONPATH PYTHONOPTIMIZE
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_)
mpiifx --version > compiler.txt
cmp compiler.txt "$old/compiler.txt"
python=/home/kjhan/miniconda3/bin/python
"$python" - "$parent" <<'PY'
from pathlib import Path
import struct
import sys

import numpy as np

# Translate every input field and the refinement mask together in the
# periodic box. The upper faces of the refined block then lie at 0.5,
# where the native Hilbert decomposition can put coarse and fine leaves
# on opposite ranks. The shift preserves all initial cell values.
parent = Path(sys.argv[1])
for level in (6, 7):
    name = f"ic{level}"
    Path(name).mkdir()
    for source in sorted((parent / name).glob("ic_*")):
        with source.open("rb") as handle:
            header_size, = struct.unpack("<i", handle.read(4))
            header = handle.read(header_size)
            nx, ny, nz = struct.unpack_from("<3i", header)
            if (nx, ny, nz) != (2**level,) * 3 or handle.read(4) != struct.pack("<i", header_size):
                raise ValueError(f"unexpected GRAFIC header in {source}")
            values = np.fromfile(handle, dtype="<u4").reshape(nz, ny * nx + 2)
        record_size = nx * ny * 4
        if not np.all(values[:, [0, -1]] == record_size):
            raise ValueError(f"unexpected GRAFIC plane records in {source}")
        shift = -nx // 8
        fields = values[:, 1:-1].reshape(nz, ny, nx)
        values[:, 1:-1] = np.roll(fields, (shift,) * 3, axis=(0, 1, 2)).reshape(nz, nx * ny)
        with (Path(name) / source.name).open("xb") as handle:
            handle.write(struct.pack("<i", header_size))
            handle.write(header)
            handle.write(struct.pack("<i", header_size))
            values.tofile(handle)
PY
sha256sum ic{6,7}/ic_* > translated_ic.sha256
"$python" - "$old" > build.log 2>&1 <<'PY'
from hashlib import sha256
from pathlib import Path
import shlex
import subprocess
import sys

donor = Path(sys.argv[1])
bin_dir = donor / "source/bin"
commands = (donor / "make.log").read_text().splitlines()
template = shlex.split(next(line for line in commands
                            if line.startswith("mpiifx ") and line.endswith(" -o qumond_composite.o")))
flags = template[:template.index("-c")]
flags[flags.index("-I../patch/lagRamses")] = "-Ipatch/lagRamses"
flags += [f"-I{bin_dir}"]
adaptive = Path("adaptive_loop.original.f90").read_text()
marker = "  if(nrestart==0) call morton_hash_build_and_verify()\n"
if adaptive.count(marker) != 1:
    raise ValueError("expected one post-initialization call to rebuild the Morton hashes")
Path("adaptive_loop.audit.f90").write_text(adaptive.replace(
    marker, marker + "  call check_qumond_native_partition()\n  call clean_stop\n"))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def execute(argv):
    print(shlex.join(argv), flush=True)
    subprocess.run(argv, check=True)


sources = {
    "mpi_mod.o": "amr/mpi_mod.f90",
    "qumond_composite.o": "patch/lagRamses/qumond_composite.f90",
    "qumond_native_partition.o": "patch/lagRamses/qumond_native_partition.f90",
    "qumond_composite_clouds.o": "patch/lagRamses/qumond_composite_clouds.f90",
    "qumond_native_partition_check.o": "tests/qumond_native_partition_check.f90",
    "adaptive_loop.jaehyun.o": "adaptive_loop.audit.f90",
}
for obj, source in sources.items():
    execute(flags + ["-c", source, "-o", obj])
link = shlex.split(next(line for line in commands
                       if line.startswith("mpiifx ") and " -o ramses_final3d " in line))
inherited = [bin_dir / arg for arg in link if arg.endswith(".o") and arg not in sources]
manifest = {path: digest(path) for path in inherited}
Path("inherited_objects.sha256").write_text("".join(f"{value}  {path}\n" for path, value in manifest.items()))
args = [str(bin_dir / arg) if arg.endswith(".o") and arg not in sources else arg for arg in link]
args[args.index("-o"):args.index("-o")] = ["mpi_mod.o", "qumond_native_partition.o", "qumond_native_partition_check.o"]
execute(args)
if any(digest(path) != value for path, value in manifest.items()):
    raise ValueError("an inherited object changed during linking")
PY
for n in 1 3 4; do
    cmp ranks_1/run/effective.nml "ranks_$n/run/effective.nml"
    (cd "ranks_$n/run"
     srun --ntasks="$n" --mpi=pmi2 --cpu-bind=cores ../../ramses_final3d effective.nml > run.log
     test "$(grep -c '^RAR_QUMOND_NATIVE_PARTITION_V1' run.log)" = 1
     test "$(grep -c '^RAR_QUMOND_NATIVE_CLOUD_MPI_V1' run.log)" = 1
     test -z "$(find . -maxdepth 1 -name 'output_*' -print -quit)")
done
grep -h '^RAR_QUMOND_NATIVE_PARTITION_V1' ranks_{1,3,4}/run/run.log > comparison.txt
grep -h '^RAR_QUMOND_NATIVE_CLOUD_MPI_V1' ranks_{1,3,4}/run/run.log > cloud_comparison.txt
"$python" - <<'PY'
from pathlib import Path
from math import isclose

cloud_rows = Path("cloud_comparison.txt").read_text().splitlines()
for row, ranks in zip(cloud_rows, (1, 3, 4), strict=True):
    _, n, crossed, total, rho, force = row.split()
    if int(n) != ranks or (ranks > 1 and int(crossed) == 0):
        raise ValueError(f"cloud did not exercise the expected partition at {ranks} ranks")
    if not isclose(float(total), 2.4, rel_tol=1e-12) or max(float(rho), float(force)) > 1e-12:
        raise ValueError(f"cloud comparison disagrees with direct integration at {ranks} ranks")

one, three, four = [line.split()[1:] for line in Path("comparison.txt").read_text().splitlines()]
for expected_rank_count, row in zip((1, 3, 4), (one, three, four)):
    if int(row[0]) != expected_rank_count or one[1:3] != row[1:3] or row[6] != "0":
        raise ValueError("different native leaf or face counts or an unpaired face")
    for a, b in zip(one[7:12], row[7:12]):
        if not isclose(float(a), float(b), rel_tol=2e-11, abs_tol=1e-13):
            raise ValueError(f"native norm differs for {row[0]} ranks: {a}, {b}")
    if any(abs(float(residual)) > 1e-10 for residual in row[12:]):
        raise ValueError(f"native flux does not integrate to zero for {row[0]} ranks")
if not any(int(row[4]) > 0 for row in (three, four)):
    raise ValueError("the partitions did not exercise shared coarse-fine faces")
if not any(int(row[5]) > 0 for row in (three, four)):
    raise ValueError("the partitions did not exercise shared periodic faces")
PY
sha256sum --status -c parents.sha256
sha256sum --status -c translated_ic.sha256
sha256sum ramses_final3d job.sbatch revision.txt storage.txt compiler.txt parents.sha256 build.log \
    adaptive_loop.*.f90 inherited_objects.sha256 translated_ic.sha256 comparison.txt cloud_comparison.txt {amr,patch/lagRamses,tests}/* \
    ranks_{1,3,4}/run/{effective.nml,run.log} > artifacts.sha256
echo QUMOND_NATIVE_PARTITION_CHECKED > COMPLETE
