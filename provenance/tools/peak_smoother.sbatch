#!/bin/bash
#SBATCH --job-name=rar-smooth
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_smoother_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_smoother_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_smoother.sbatch")
build=$base/builds/peak_morton_1775113
(cd "$build";grep -Fxq WIDE_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
out=$base/analysis/peak_smoother_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_FFT_PRECOND=1
bin=$build/source/bin
src=$build/source/patch/lagRamses
ref=provenance/results/peak_deep_force_1775251
for f in deep.f90 runtime40.f90 runtime200.f90 200_24.log;do
    git -C "$repo" show "$rev:$ref/$f" > "$f"
done
git -C "$repo" show "$rev:provenance/tools/peak_smoother.inc" > smoother.inc
cmp "$src/qumond_composite.f90" <(git -C "$repo" show "$rev:patch/lagRamses/qumond_composite.f90")
sed '/^    ! One fixed damped Jacobi correction/,/^    z=z+(2d0\/3d0)/c\#include "smoother.inc"' "$src/qumond_composite.f90" > composite.f90
grep -Fxq '#include "smoother.inc"' composite.f90
echo "Fixed spherical L24 field test only. No time integration, snapshots or backups. 1 GiB budget." > policy.txt
sha256sum deep.f90 runtime*.f90 composite.f90 smoother.inc 200_24.log "$build"/{objects.sha256,epoch0.log} > inputs.sha256
mpiifx -qopenmp -fpp -I"$bin" -I"$src" -DMORTON128 -DQUADHILBERT -check bounds -O1 -c deep.f90
read -ra args < <(grep ' -o test_qumond_fixed_epoch ' "$build/epoch0.log")
for i in "${!args[@]}";do
 case "${args[i]}" in
 test_qumond_fixed_epoch.o) args[i]=deep.o;;
 test_qumond_fixed_epoch) args[i]=deep;;
 qumond_composite.o) args[i]=composite.o;;
 qumond_composite_runtime.o) args[i]=runtime.o;;
 *.o) args[i]="$bin/${args[i]}";;
 esac
done
test "${args[0]}" = mpiifx
flags=(-qopenmp -O3 -fpp -I"$bin" -I"$src" -I/home/kjhan/local/include -DNVECTOR=32 -DNDIM=3 -DNPRE=8 -DNENER=0 -DNVAR=18 -DSOLVER=hydro -DLONGINT -DQUADHILBERT -DOUTPUT_PARTICLE_POTENTIAL -DMORTON128 -DHDF5 -DUSE_FFTW -DPHASE0_STELLAR_ENRICHMENT)
TIMEFORMAT='%R'
for pair in 200_1 40_4 40_8 40_16 40_1;do
    degree=${pair#*_}
    mpiifx "${flags[@]}" -DTEST_DEGREE="$degree" -c composite.f90 -o composite.o
    mpiifx "${flags[@]}" -c runtime"${pair%_*}".f90 -o runtime.o
    "${args[@]}"
    { time srun --mpi=pmi2 -n1 ./deep 24 > "$pair.log" 2>&1; } 2> "$pair.time" || grep -q 'solve did not converge' "$pair.log"
    grep -q N_STATUS "$pair.log"
    grep -Eq 'RMS|solve did not converge' "$pair.log"
done
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -IsB - <<'PY' > summary.json
import json, math, pathlib
def rms(path):
    return next([float(x) for x in line.split()[-2:]] for line in path.read_text().splitlines() if line.strip().startswith('RMS'))
ref=rms(pathlib.Path("200_24.log"))
report={}
for timing in sorted(pathlib.Path().glob("*.time")):
    log=timing.with_suffix(".log")
    statuses=[line.split() for line in log.read_text().splitlines() if "_STATUS" in line]
    success=len(statuses)==2 and all(int(s[1])==0 for s in statuses)
    row=dict(seconds=float(timing.read_text()),iterations=[int(s[2]) for s in statuses],
             residuals=[float(s[3]) for s in statuses],converged=success)
    if success:
        row['rms']=rms(log)
        assert max(row['residuals'])<=1e-9
        assert all(math.isclose(a,b,rel_tol=1e-5) for a,b in zip(row['rms'],ref,strict=True))
    report[timing.stem]=row
assert report["200_1"]["converged"]
print(json.dumps(report,indent=2,allow_nan=False))
PY
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt policy.txt inputs.sha256 smoother.inc *.time *.log summary.json > artifacts.sha256
echo FIXED_SMOOTHER_MEASURED > COMPLETE
