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
mode=${2:-fixed}
[[ "$mode" == fixed || "$mode" == adaptive || "$mode" == profile || "$mode" == weak_flux || "$mode" == weak_flux_tip ]]
fft_revision=5963f8f0806f9c3682709b087d125e3d1dc641e3
script=provenance/tools/qumond_g434_fft_build.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$script")
verified=$base/runs/qumond_mpi_stellar_1763434
restart=$base/runs/rar_hilbert_restore_1763618
prior_fft=$base/builds/qumond_g434_fft_1763875
if [[ "$mode" == adaptive || "$mode" == weak_flux || "$mode" == weak_flux_tip ]]; then
    restart=$base/runs/rar_hilbert_restore_1763964
    (cd "$prior_fft"
     grep -Fxq G434_MPI_FFT_RELINK_VERIFIED COMPLETE
     sha256sum --strict --status -c artifacts.sha256 parents.sha256 reference_objects.sha256)
fi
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
object_revision=$fft_revision
if [[ "$mode" == profile || "$mode" == weak_flux_tip ]]; then
    object_revision=$rev
    git -C "$repo" diff --quiet "$fft_revision" "$rev" -- patch/lagRamses/amr_index.h
    git -C "$repo" merge-base --is-ancestor "$fft_revision" "$rev"
fi
printf '%s\n' "$object_revision" > object_revision.txt
git -C "$repo" archive "$object_revision" -- patch/lagRamses/{amr_index.h,qumond_composite.f90} | tar xf -
if [[ "$mode" == adaptive || "$mode" == weak_flux || "$mode" == weak_flux_tip ]]; then
    sha256sum "$prior_fft/artifacts.sha256" "$restart/ramses_final3d" >> parents.sha256
    if [[ "$mode" != weak_flux_tip ]]; then
        cmp patch/lagRamses/qumond_composite.f90 "$prior_fft/patch/lagRamses/qumond_composite.f90"
    fi
    if [[ "$mode" == adaptive ]]; then
        cp "$prior_fft/qumond_composite.o" .
    else
        git -C "$repo" show "$rev:provenance/tools/qumond_external_recenter.patch" > external_recenter.patch
        patch --batch --forward --fuzz=0 -p1 < external_recenter.patch
    fi
fi
module purge
module load intel/tbb/2022.3 intel/umf/1.0.2 intel/compiler-rt/2025.3.0 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$verified/compiler.txt"
python=/home/kjhan/miniconda3/bin/python
"$python" -EsB - "$verified" "$restart" "$mode" <<'PY' > build.log 2>&1
import hashlib
from pathlib import Path
import shlex
import subprocess
import sys

verified, restart = map(Path,sys.argv[1:3])
adaptive = sys.argv[3] in ("adaptive", "weak_flux", "weak_flux_tip")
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
if adaptive:
    checkpoint_units.add("flag_utils.kjhan.o")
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
if sys.argv[3] != "adaptive":
    run(compile_args)
optimized = ["qumond_composite.o" if Path(x).name=="qumond_composite.o" else x for x in reference]
optimized[out] = "ramses_final3d"
run(optimized)
PY
nm -u qumond_composite.o > symbols.txt
grep -q 'fftw_mpi_execute_dft_r2c' symbols.txt
sha256sum --status -c parents.sha256 reference_objects.sha256
sha256sum ramses_final3d reference-final3d qumond_composite.o symbols.txt compiler.txt job.sbatch \
    revisions.txt object_revision.txt build.log storage.txt parents.sha256 reference_objects.sha256 patch/lagRamses/* > artifacts.sha256
test "$(du -sb . | cut -f1)" -lt 268435456
if [[ "$mode" == adaptive ]]; then
    cmp qumond_composite.o "$prior_fft/qumond_composite.o"
    echo G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED > COMPLETE
elif [[ "$mode" == profile ]]; then
    echo G434_MPI_FFT_PROFILE_RELINK_VERIFIED > COMPLETE
elif [[ "$mode" == weak_flux || "$mode" == weak_flux_tip ]]; then
    sha256sum external_recenter.patch >> artifacts.sha256
    echo G434_MPI_FFT_EXTERNAL_RECENTER_RELINK_VERIFIED > COMPLETE
else
    echo G434_MPI_FFT_RELINK_VERIFIED > COMPLETE
fi
