#!/bin/bash
#SBATCH --job-name=rar-g434-fft-build
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:12:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_fft_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_g434_fft_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
fft_revision=5963f8f0806f9c3682709b087d125e3d1dc641e3
script=provenance/tools/qumond_g434_fft_build.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$script")
verified=$base/runs/qumond_mpi_stellar_1763434
restart=$base/runs/rar_hilbert_restore_1763618
small=$base/runs/qumond_mpi_stellar_1763716
(cd "$verified"
 grep -Fxq RAR_QUMOND_MPI_SINK_VERIFIED COMPLETE
 sha256sum --status -c artifacts.sha256 parents.sha256 inherited_objects.sha256)
(cd "$restart"; grep -Fxq HILBERT_STREAMING_CHECKPOINT_VERIFIED COMPLETE; sha256sum --status -c artifacts.sha256)
(cd "$small"; grep -Fxq RAR_QUMOND_MPI_SINK_VERIFIED COMPLETE; sha256sum --status -c artifacts.sha256)
git -C "$repo" diff --quiet "$fft_revision" "$(cat "$small/revision.txt")" -- patch/lagRamses/qumond_composite.f90
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 268435456
out=$base/builds/qumond_g434_fft_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" "$fft_revision" > revisions.txt
printf 'Isolated compile and links only. Zero snapshots and backups. File budget 256 MiB. Available bytes %s.\n' "$free" > storage.txt
sha256sum "$verified"/{artifacts,inherited_objects}.sha256 "$restart/artifacts.sha256" "$small/artifacts.sha256" > parents.sha256
git -C "$repo" archive "$fft_revision" -- patch/lagRamses/{amr_index.h,qumond_composite.f90} | tar xf -
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$verified/compiler.txt"
python=/home/kjhan/miniconda3/bin/python
"$python" -EsB - "$verified" "$restart" <<'PY' > build.log 2>&1
import hashlib
from pathlib import Path
import shlex
import subprocess
import sys

verified, restart = map(Path,sys.argv[1:])
lines = (verified/"build.log").read_text().splitlines()
compile_args = shlex.split(next(line for line in lines
                                if line.startswith("mpiifx ") and line.endswith(" -o qumond_composite.o")))
compile_args.insert(1, f"-I{verified}")
link = shlex.split(next(line for line in lines
                        if line.startswith("mpiifx ") and " -o ramses_final3d " in line))
def run(args):
    print(shlex.join(args),flush=True)
    subprocess.run(args,check=True)

checkpoint_units = {"poisson_commons.o", "qumond_composite_particles.o", "qumond_composite_runtime.o",
                    "init_part.o", "init_time.kjhan.o", "amr_step.jaehyun.o",
                    "adaptive_loop.jaehyun.o", "backup_hdf5.o", "restore_hdf5.o"}
reference = []
for arg in link:
    name = Path(arg).name
    if name in checkpoint_units:
        reference.append(str(restart/name))
    elif name.endswith(".o"):
        reference.append(str(verified/arg))
    else:
        reference.append(arg)
assert len([x for x in reference if Path(x).name=="qumond_composite.o"])==1
out = reference.index("-o")+1
reference[out] = "reference-final3d"
objects = [Path(x) for x in reference if x.endswith(".o")]
with Path("reference_objects.sha256").open("w") as stream:
    for path in objects:
        stream.write(f"{hashlib.sha256(path.read_bytes()).hexdigest()}  {path}\n")
run(reference)
run(["cmp", "reference-final3d", str(restart/"ramses_final3d")])
run(compile_args)
optimized = ["qumond_composite.o" if Path(x).name=="qumond_composite.o" else x for x in reference]
optimized[out] = "ramses_final3d"
run(optimized)
PY
nm -u qumond_composite.o > symbols.txt
grep -q 'fftw_mpi_execute_dft_r2c' symbols.txt
sha256sum --status -c parents.sha256 reference_objects.sha256
sha256sum ramses_final3d reference-final3d qumond_composite.o symbols.txt compiler.txt job.sbatch \
    revisions.txt build.log storage.txt parents.sha256 reference_objects.sha256 patch/lagRamses/* > artifacts.sha256
test "$(du -sb . | cut -f1)" -lt 268435456
echo G434_MPI_FFT_RELINK_VERIFIED > COMPLETE
