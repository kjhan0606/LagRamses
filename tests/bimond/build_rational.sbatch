#!/bin/bash
#SBATCH --job-name=rar-bim-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/bimond_rational_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/bimond_rational_build_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass the full Git commit for this build}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
script=tests/bimond/build_rational.sbatch
cmp "$0" <(git -C "$repo" show "$revision:$script")

record=/gpfs/kjhan/RAR_QUMOND/builds/bimond_rational_${SLURM_JOB_ID:?}
mkdir "$record"
trap 'touch "$record/FAILED"' ERR
test "$(df -B1 --output=avail "$record" | tail -1)" -gt 2147483648
cp "$0" "$record/job.sbatch"
git clone --shared --no-checkout "$repo" "$record/source"
# The solver build uses tracked sources and tests. Archived research outputs
# do not enter the build and can dominate GPFS checkout time.
git -C "$record/source" sparse-checkout set --no-cone '/*' '!/provenance/'
git -C "$record/source" checkout --detach "$revision"
git -C "$record/source" log -1 --format=fuller > "$record/revision.txt"

module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
module list > "$record/modules.txt" 2>&1
mpiifx --version > "$record/compiler.txt"
export OMP_NUM_THREADS=1
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
# Match the archived Grammar FFTW/HDF5 CPU build. These objects resolve
# references from common modules in SNRT=0 builds.
helpers='dust_pah_atomization.o dust_pah_hydrogen.o dust_pah_live_model.o dust_pah_radiation.o dust_stochastic.o snrt_dust_contract.o snrt_dust_ir.o snrt_moving_scatter.o'
make_args=(NVECTOR=32 HDF5=1 USE_FFTW=1 USE_CUDA=0 SNRT=0 "SNRT_MODOBJ=$helpers")
printf '%s\n' "${make_args[@]}" > "$record/build_options.txt"
make -j1 -C "$record/source/bin" "${make_args[@]}" > "$record/make.log" 2>&1

cp "$record/source/bin/ramses_final3d" "$record/ramses_final3d"
test -x "$record/ramses_final3d"
cd "$record"
# Verify the actual linked binary without running the simulation.
grep -Fq -- '-c ../patch/lagRamses/amr_step.jaehyun.f90' make.log
grep -Fq -- '-c ../patch/cuRamses/umuscl.kjhan.f90' make.log
grep -aFq 'BIMOND_RATIONAL_SOLVE' ramses_final3d
nm --defined-only ramses_final3d | grep -Ei ' [Tt] .*bimond_' > bimond_symbols.txt
for routine in rational_grid rational_fields finish_fields; do
    grep -Eiq " [Tt] .*bimond_${routine}_?$" bimond_symbols.txt
done
sha256sum ramses_final3d job.sbatch build_options.txt modules.txt compiler.txt \
    revision.txt bimond_symbols.txt source/patch/lagRamses/{amr_step.jaehyun,bimond_rational}.f90 > payload.sha256
sha256sum -c --quiet payload.sha256
printf 'BUILD_COMPLETE\n' > COMPLETE
