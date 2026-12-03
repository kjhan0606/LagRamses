#!/bin/bash
#SBATCH --job-name=rar-cosmo-step
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_cosmo_step_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_cosmo_step_%j.err
set -Eeuo pipefail
umask 077
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
revision=${1:?Pass the full source revision}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/qumond_cosmo_step.sbatch")
free=$(df -B1 --output=avail "$base" | tail -1)
root=$base/runs/qumond_cosmo_step_${SLURM_JOB_ID:?}
mkdir "$root"
trap 'touch "$root/FAILED"' ERR
cd "$root"
printf '%s\n' 'purpose=short cosmological adiabatic gas evolution at z=49' \
    'mesh=fixed periodic, levels 3/4/5, 1 rank' 'steps=2 Newtonian, 2 QUMOND, 4 QUMOND half steps' \
    'noutput=1 aout=1.1 tout=1e100 foutput=1000000000 fbackup=1000000000' \
    'expected full dumps=0; planned full dump bytes=0; reserve for worktree, build, field and kick tables=2 GiB' \
    "free_bytes=$free" > output_policy.txt
test "$free" -gt 2147483648
printf '%s\n' "$revision" > revision.txt
cp "$0" job.sbatch
git clone --quiet --shared --no-checkout "$repo" source
git -C source checkout --quiet --detach "$revision"
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
module list > modules.txt 2>&1
mpiifx --version > compiler.txt
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
# Common modules in the project's radiation-free CPU configuration link these objects.
helpers='dust_pah_atomization.o dust_pah_hydrogen.o dust_pah_live_model.o dust_pah_radiation.o dust_stochastic.o snrt_dust_contract.o snrt_dust_ir.o snrt_moving_scatter.o'
args=(NVECTOR=32 HDF5=1 USE_FFTW=1 USE_CUDA=0 SNRT=0 "SNRT_MODOBJ=$helpers")
# Intel's optimizer exceeded the 8 GiB allocation while compiling umuscl.
# Keep the normal preprocessor and MPI/OpenMP flags for this small regression.
args+=('--eval=%.o: private FFLAGS += -O0')
printf '%s\n' "${args[@]}" > build_options.txt
make -C source/bin -j1 "${args[@]}" > make.log 2>&1
exe=$root/source/bin/ramses_final3d
sha256sum "$exe" > executable.sha256
test_script=$root/source/tests/check_qumond_cosmo_step.py
python=/home/kjhan/miniconda3/bin/python
env -u LD_LIBRARY_PATH "$python" -B "$test_script" prepare "$root"
export RAR_QUMOND_STAGE_HISTORY=1 RAR_QUMOND_COMPOSITE_PUBLISH=1 RAR_QUMOND_COMPOSITE_EVOLVE=1
export RAR_QUMOND_COMPOSITE_EXPORT=1 RAR_QUMOND_GRAVITY_KICKS=1
unset RAR_QUMOND_STELLAR_SOURCES RAR_QUMOND_SINK_SOURCES RAR_QUMOND_COMPOSITE_CONTINUUM
sha256sum ic*/ic_* */effective.nml > inputs.sha256
for name in newtonian qumond qumond_half; do
    path=$root/$name/effective.nml
    printf '%s\n' "$path" >> effective_namelist_paths.txt
    for setting in 'cosmo=.true.' 'hydro=.true.' 'pic=.false.' 'noutput=1' 'aout=1.1' 'tout=1.0d100' \
            'foutput=1000000000' 'fbackup=1000000000' 'abort_on_mg_nonconvergence=.true.'; do
        grep -Fxq " $setting" "$path"
    done
done
for name in newtonian qumond qumond_half; do
    export RAR_QUMOND_EVOLVE_DT=0.02
    if [[ $name == qumond_half ]]; then export RAR_QUMOND_EVOLVE_DT=0.01; fi
    (cd "$name" && srun --mpi=pmi2 --ntasks=1 --cpu-bind=cores "$exe" effective.nml > run.log 2>&1)
    grep -Fq 'Run completed' "$name/run.log"
    grep -Fq 'RAR_QUMOND_EVOLVE_END_V1' "$name/run.log"
    if grep -Eiq 'failed to converge|NaN/Inf detected|QUMOND composite publication failed|FATAL:' "$name/run.log"; then exit 1; fi
    if compgen -G "$name/output_*" >/dev/null; then exit 1; fi
done
env -u LD_LIBRARY_PATH "$python" -B "$test_script" check "$root" > summary.json
sha256sum -c --status inputs.sha256
sha256sum summary.json */run.log */composite_*.tsv */gravity_kicks_*.tsv > results.sha256
printf 'COSMO_STEP_VERIFIED\n' > COMPLETE
