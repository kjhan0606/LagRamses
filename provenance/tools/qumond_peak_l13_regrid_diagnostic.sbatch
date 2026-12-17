#!/bin/bash
#SBATCH --job-name=rar-q-l13-remap-diag
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=320G
#SBATCH --time=03:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_peak_l13_regrid_diag_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_peak_l13_regrid_diag_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?pinned revision}
runner=provenance/tools/qumond_peak_l13_regrid_diagnostic.sbatch
cmp "$0" <(git -C "$repo" show "$rev:$runner")
failed=$base/runs/qumond_peak_l13_gate_1768859
reference=$base/builds/qumond_g434_fft_1764118
restore=$base/runs/rar_hilbert_restore_1763964
objects=$base/builds/paired_fft_1760792/source/bin
mpi=$base/runs/qumond_mpi_stellar_1763434
(cd "$failed"; test -f FAILED; sha256sum --strict --status -c inputs.sha256)
(cd "$reference"; grep -Fxq G434_ADAPTIVE_MPI_FFT_RELINK_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256 reference_objects.sha256)
cmp "$failed/ramses_final3d" "$reference/ramses_final3d"
free=$(df -B1 --output=avail "$base" | tail -1)
test "$free" -gt 2147483648
root=$base/runs/qumond_peak_l13_regrid_diag_${SLURM_JOB_ID:?}
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
printf '%s\n' "$rev" > revision.txt
cp "$failed/effective.nml" .
for level in 8 9 10 11 12 13; do ln -s "$failed/ic$level" "ic$level"; done
ln -s "$failed/ssp" ssp
mkdir -p patch/lagRamses
for name in qumond_composite_runtime.f90 amr_index.h; do cp "$restore/patch/lagRamses/$name" patch/lagRamses/; done
git -C "$repo" show "dc1f2173e99278085301d8cc63d55900778cd057:patch/lagRamses/qumond_composite_runtime.f90" | cmp - patch/lagRamses/qumond_composite_runtime.f90
git -C "$repo" show "$rev:provenance/tools/qumond_peak_l13_regrid_diagnostic.patch" > diagnostic.patch
patch --batch --forward --fuzz=0 -p1 < diagnostic.patch
for setting in 'nrestart=0' 'nstepmax=1' 'noutput=1' 'aout=1.1' 'tout=1.0d100' 'foutput=1000000000' 'fbackup=1000000000' 'levelmax=13' 'hydro=.true.' 'cosmo=.true.'; do
    grep -Fxq "$setting" <(sed 's/^[[:space:]]*//' effective.nml)
done
printf '%s\n' 'Reproduce failed L13 first-step AMR remap with independent native mass diagnostics. Original conservation thresholds unchanged.' \
    "Effective namelist=$root/effective.nml. noutput=1 aout=1.1 tout=1e100 foutput=fbackup=1e9 nstepmax=1. No snapshots or backups. Free bytes=$free; diagnostic budget 2 GiB." > output_policy.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
mpiifx --version > compiler.txt
cmp compiler.txt "$reference/compiler.txt"
/home/kjhan/miniconda3/bin/python -B - "$reference" "$restore" "$objects" "$mpi" > build.log 2>&1 <<'PY'
from pathlib import Path
import shlex, subprocess, sys
reference, restore, objects, mpi = map(Path, sys.argv[1:])
commands = (objects.parent.parent / 'make.log').read_text().splitlines()
template = shlex.split(next(line for line in commands if line.startswith('mpiifx ') and ' -c ../patch/lagRamses/poisson_commons.f90 ' in line))
flags = template[:template.index('-c')]
flags[flags.index('-I../patch/lagRamses')] = '-Ipatch/lagRamses'
flags[1:1] = ['-I.', f'-I{restore}', f'-I{mpi}', f'-I{objects}']
unit = 'qumond_composite_runtime.o'
cmd = flags + ['-c', 'patch/lagRamses/qumond_composite_runtime.f90', '-o', unit]
print(shlex.join(cmd), flush=True)
subprocess.run(cmd, check=True)
link = shlex.split(next(line for line in (reference / 'build.log').read_text().splitlines() if line.startswith('mpiifx ') and ' -o ramses_final3d ' in line))
assert sum(Path(arg).name == unit for arg in link) == 1
for i, arg in enumerate(link):
    if Path(arg).name == unit:
        link[i] = unit
    elif arg.endswith('.o') and not Path(arg).is_absolute():
        link[i] = str(reference / arg)
print(shlex.join(link), flush=True)
subprocess.run(link, check=True)
PY
grep -aFq RAR_REGRID_NATIVE_MASS_V1 ramses_final3d
sha256sum job.sbatch revision.txt effective.nml diagnostic.patch patch/lagRamses/* compiler.txt build.log output_policy.txt ramses_final3d "$failed/inputs.sha256" "$reference/artifacts.sha256" > inputs.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_STELLAR_PIC=1 RAR_QUMOND_STELLAR_SOURCES=1 RAR_NATIVE_PARTICLE_ROLE=baryon
export RAR_QUMOND_SINK_SOURCES=1 RAR_QUMOND_FRESH_SINK=1 RAR_GLOBAL_INVENTORY=1
export RAR_QUMOND_FFT_PRECOND=1 RAR_QUMOND_EVOLVE_DT=0.01 RAR_COOLING_FRW_INTEGRAL=1
export RAR_QUMOND_MPI_FFT=1 RAR_QUMOND_COMPOSITE_REGRID=1 RAR_QUMOND_ZOOM_TRACER=1
export RAR_NATIVE_PARTICLE_CLOUD_WIDTH=0.000244140625 RAR_NATIVE_SINK_CLOUD_WIDTH=0.000244140625
export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
if srun --mpi=pmi2 --cpu-bind=cores --distribution=block:block --output=rank_%t.log --error=rank_%t.log ./ramses_final3d effective.nml </dev/null; then
    status=0
else
    status=$?
fi
printf '%s\n' "$status" > native_exit.txt
shopt -s nullglob
outputs=(output_[0-9]* backup_[0-9]*)
test "${#outputs[@]}" = 0
grep -F RAR_REGRID_NATIVE_MASS_V1 rank_0.log > native_mass.txt
grep -F RAR_REGRID_MASS_CHECK_V1 rank_0.log > composite_mass.txt
sha256sum --strict --status -c inputs.sha256
sha256sum inputs.sha256 native_exit.txt native_mass.txt composite_mass.txt rank_*.log > artifacts.sha256
echo QUMOND_L13_REGRID_DIAGNOSTIC_MEASURED > COMPLETE
