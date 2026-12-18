#!/bin/bash
#SBATCH --job-name=rar-deep-force
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:15:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_deep_force_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_deep_force_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_deep_force.sbatch")
build=$base/builds/peak_morton_1775113
(cd "$build";grep -Fxq WIDE_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
out=$base/analysis/peak_deep_force_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_deep_force.f90" > deep.f90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_FFT_PRECOND=1
bin=$build/source/bin
sed -i "/^ use amr_commons/i use mpi, only: mpi_init,mpi_finalize" deep.f90
sed -i "/call get_command_argument/i call mpi_init(ierr)" deep.f90
sed -i "/^end program/i call mpi_finalize(ierr)" deep.f90
mpiifx -qopenmp -fpp -I"$bin" -I"$build/source/patch/lagRamses" -DMORTON128 -DQUADHILBERT -check bounds -O1 -c deep.f90
read -ra args < <(grep ' -o test_qumond_fixed_epoch ' "$build/epoch0.log")
for i in "${!args[@]}";do
 case "${args[i]}" in
 test_qumond_fixed_epoch.o) args[i]=deep.o;;
 test_qumond_fixed_epoch) args[i]=deep;;
 qumond_composite_runtime.o) args[i]=runtime.o;;
 *.o) args[i]="$bin/${args[i]}";;
 esac
done
test "${args[0]}" = mpiifx
src=$build/source/patch/lagRamses
cmp "$src/qumond_composite_runtime.f90" <(git -C "$repo" show "$rev:patch/lagRamses/qumond_composite_runtime.f90")
sed -e '67a\    print *, "N_STATUS",ierr,iterations(1),residual(1)' -e '90a\    print *, "Q_STATUS",ierr,iterations(2),residual(2)' "$src/qumond_composite_runtime.f90" > runtime40.f90
sed 's/1200,40,iterations/1200,200,iterations/g' runtime40.f90 > runtime200.f90
sha256sum deep.f90 runtime*.f90 "$build"/{objects.sha256,epoch0.log} > inputs.sha256
for restart in 40 200;do
 mpiifx -qopenmp -O3 -fpp -I"$bin" -I"$src" -DNVECTOR=32 -DNDIM=3 -DNPRE=8 -DNENER=0 -DNVAR=18 -DSOLVER=hydro -DLONGINT -DQUADHILBERT -DOUTPUT_PARTICLE_POTENTIAL -DMORTON128 -DHDF5 -DUSE_FFTW -DPHASE0_STELLAR_ENRICHMENT -c runtime$restart.f90 -o runtime.o
 "${args[@]}"
 for l in 22 23 24;do
    log=${restart}_$l.log
    srun --mpi=pmi2 -n1 ./deep "$l" > "$log" 2>&1 || grep -q 'solve did not converge' "$log"
    grep -q N_STATUS "$log"
    grep -Eq 'RMS|solve did not converge' "$log"
 done
done
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt deep.f90 runtime*.f90 inputs.sha256 *.log > artifacts.sha256
echo DEEP_FORCE_DIAGNOSTICS > COMPLETE
