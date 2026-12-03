#!/bin/bash
#SBATCH --job-name=rar-map-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/rar_map_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/rar_map_build_%j.err
set -Eeuo pipefail
umask 077

repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
revision=${1:?Pass the full Git commit for this build}
test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
script=provenance/tools/rar_disc_map_build.sbatch
cmp "$0" <(git -C "$repo" show "$revision:$script")

record=/gpfs/kjhan/RAR_QUMOND/builds/disc_map_${SLURM_JOB_ID:?}
mkdir "$record"
trap 'touch "$record/FAILED"' ERR
git clone --shared --no-checkout "$repo" "$record/source"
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
make -C "$record/source/bin" "${make_args[@]}" > "$record/make.log" 2>&1

cp "$record/source/bin/ramses_final3d" "$record/ramses_final3d"
test -x "$record/ramses_final3d"
# The map header is unique to the new fixed-source reader. Check the binary
# itself, as well as the object path in the compiler log.
grep -aFq 'LAGRAMSES_DISC_MAP_V1' "$record/ramses_final3d"
grep -Fq -- '-c ../patch/cuRamses/rho_ana.kjhan.f90' "$record/make.log"
(cd "$record" && sha256sum ramses_final3d source/patch/cuRamses/rho_ana.kjhan.f90 > payload.sha256)
printf 'BUILD_COMPLETE\n' > "$record/COMPLETE"
