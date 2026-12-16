#!/bin/bash
#SBATCH --job-name=rar-q-mpi-gas
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:25:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_evolution_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_evolution_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=$1
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_mpi_evolution.sbatch")
available=$(df -B1 --output=avail "$base" | tail -1)
test "$available" -gt 1073741824
out=$base/runs/qumond_mpi_evolution_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$revision" > revision.txt
old=$base/builds/qumond_mpi_1762512
parent=$base/runs/qumond_cosmo_step_1747147
(cd "$old"; grep -Fxq QUMOND_MPI_CPU_LINK_VERIFIED COMPLETE; sha256sum --status -c inputs.sha256 artifacts.sha256)
(cd "$parent"; grep -Fxq COSMO_STEP_VERIFIED COMPLETE; sha256sum --status -c inputs.sha256 results.sha256)
sha256sum "$old/inputs.sha256" "$old/artifacts.sha256" "$parent/inputs.sha256" "$parent/results.sha256" > parents.sha256
git -C "$repo" archive "$revision" -- patch/lagRamses/{amr_index.h,bimond_rational.f90,amr_step.jaehyun.f90,qumond_composite.f90,qumond_native_partition.f90,poisson_commons.f90,qumond_composite_runtime.f90} \
    tests/{check_qumond_mpi_evolution.py,check_qumond_cosmo_step.py,check_grafic_zoom_reader.py,qumond_regrid_step.nml} | tar xf -
for lev in 3 4 5; do ln -s "$parent/ic$lev" "ic$lev"; done
for n in 1 4; do
    mkdir "fixed_$n" "adaptive_$n"
    cp "$parent/qumond/effective.nml" "fixed_$n/effective.nml"
    cp tests/qumond_regrid_step.nml "adaptive_$n/effective.nml"
done
for name in fixed adaptive; do
    cmp "$name"_1/effective.nml "$name"_4/effective.nml
    for setting in 'hydro=.true.' 'pic=.false.' 'sink=.false.' 'poisson=.true.' \
         'use_mond=.true.' 'use_fftw=.true.' 'gpu_fft=.false.' 'rt=.false.' 'metal=.false.' \
         'dust_mass_enabled=.false.' 't_star=0.' 'noutput=1' 'aout=1.1' 'tout=1.0d100' \
         'foutput=1000000000' 'fbackup=1000000000' 'abort_on_mg_nonconvergence=.true.'; do
        grep -Fxq " $setting" "$name"_1/effective.nml
    done
done
printf 'Two fixed-hierarchy cosmological gas steps and 24 adaptive periodic gas steps per rank count. Run paths %s/{fixed,adaptive}_{1,4}/effective.nml. One unreachable output at a=1.1 (z=-0.09091) and tout=1e100. Periodic intervals 1e9. Zero snapshots and backups. Budget 1 GiB for small force and kick tables and isolated binary. Available bytes %s.\n' \
    "$out" "$available" > output_policy.txt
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
"$python" - "$old" > build.log 2>&1 <<'PY'
from hashlib import sha256
from pathlib import Path
import shlex
import subprocess
import sys

donor = Path(sys.argv[1])
bin_dir = donor / "source/bin"
commands = (donor / "build.log").read_text().splitlines()
template = shlex.split(next(line for line in commands
                            if line.startswith("mpiifx ") and line.endswith(" -o qumond_composite.o")))
flags = template[:template.index("-c")]
flags[flags.index("-I../patch/lagRamses")] = "-Ipatch/lagRamses"
flags += [f"-I{bin_dir}"]


def execute(argv):
    print(shlex.join(argv), flush=True)
    subprocess.run(argv, check=True)


# Use the native time step. The donor includes a fixed-size, serial gas
# diagnostic in its time-step object, which cannot evolve this hierarchy.
changes = ("qumond_composite", "poisson_commons", "qumond_native_partition",
           "qumond_composite_runtime", "amr_step.jaehyun")
for source in changes:
    execute(flags + ["-c", f"patch/lagRamses/{source}.f90", "-o", f"{source}.o"])
link = shlex.split(next(line for line in commands
                       if line.startswith("mpiifx ") and " -o ramses_final3d " in line))
built = {f"{name}.o" for name in changes}
inherited = [bin_dir / arg for arg in link if arg.endswith(".o") and arg not in built]
with Path("linked_objects.sha256").open("x") as out:
    for path in inherited:
        out.write(f"{sha256(path.read_bytes()).hexdigest()}  {path}\n")
args = [str(bin_dir / arg) if arg.endswith(".o") and arg not in built else arg for arg in link]
args.insert(args.index("-o"), "qumond_native_partition.o")
execute(args)
PY
sha256sum --status -c linked_objects.sha256
sha256sum job.sbatch revision.txt parents.sha256 output_policy.txt linked_objects.sha256 \
    compiler.txt ramses_final3d patch/lagRamses/* tests/* */effective.nml > inputs.sha256
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_GRAVITY_KICKS=1 RAR_QUMOND_COMPOSITE_EXPORT=1
for name in fixed adaptive; do
    export RAR_QUMOND_EVOLVE_DT=0.02
    if [[ "$name" == adaptive ]]; then
        export RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_EVOLVE_DT=0.01
    fi
    for n in 1 4; do
        (cd "$name"_"$n"; srun --mpi=pmi2 --ntasks="$n" --cpu-bind=cores ../ramses_final3d effective.nml > run.log)
        grep -Fq 'Run completed' "$name"_"$n"/run.log
    done
done
"$python" -B tests/check_qumond_mpi_evolution.py "$out" > summary.json
sha256sum --status -c inputs.sha256 parents.sha256 linked_objects.sha256
sha256sum summary.json build.log */run.log */composite_*_leaf.tsv */gravity_kicks_*.tsv */gas_regrid_*.tsv > results.sha256
echo QUMOND_MPI_EVOLUTION_VERIFIED > COMPLETE
