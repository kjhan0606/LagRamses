#!/bin/bash
#SBATCH --job-name=rar-q-mpi-link
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/qumond_mpi_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/qumond_mpi_build.sbatch")
old=$base/builds/paired_fft_1760792
(cd "$old"
 echo 'b61d08e9f1108550671758dd36f12c2314b23e420fd2e9c8769d1dc0223f4cb3  inputs.sha256'|sha256sum --status -c
 sha256sum --status -c inputs.sha256
 grep -Fxq FFT_BUILD_VERIFIED COMPLETE)
prior=8e0319abfdea32c20414e68d004b35db7141b0ae
test "$(git -C "$old/source" rev-parse HEAD)" = "$prior"
available=$(df -B1 --output=avail "$base"|tail -1)
test "$available" -gt 4294967296
root=$base/builds/qumond_mpi_$SLURM_JOB_ID
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
printf 'Isolated full CPU link and compiled fixed-epoch regression. No evolution, simulation dumps or backups. Reserve 4 GiB. Available bytes %s.\n' "$available" > storage.txt
cp -a --reflink=auto "$old/source" source
for f in bin/Makefile patch/lagRamses/qumond_composite.f90 amr/mpi_mod.f90;do
    cmp "$old/source/$f" <(git -C "$repo" show "$prior:$f")
    git -C "$repo" show "$rev:$f" > "source/$f"
done
for f in bin/Makefile patch/lagRamses/qumond_composite.f90 amr/mpi_mod.f90;do
    diff -u "$old/source/$f" "source/$f" || test "$?" = 1
done > overlay.patch
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
unset PYTHONPATH PYTHONOPTIMIZE
for key in ${!RAR_@};do unset "$key";done
source source/provenance/tools/rar_uniform_cpu_build.sh
module -t list > modules.txt 2>&1
mpiifx --version > compiler.txt
for f in build_options.txt modules.txt compiler.txt;do cmp "$old/$f" "$f";done
sha256sum source/bin/*.o > inherited.sha256
sha256sum "$old/inputs.sha256" > parents.sha256
sha256sum job.sbatch revision.txt storage.txt parents.sha256 overlay.patch inherited.sha256 compiler.txt \
    build_options.txt modules.txt source/bin/Makefile source/patch/lagRamses/qumond_composite.f90 source/amr/mpi_mod.f90 > inputs.sha256
make -C source/bin -j1 "${args[@]}" > build.log 2>&1
test -x "$exe"
grep -Fq ' -c ../patch/lagRamses/qumond_composite.f90' build.log
grep -Fq 'mpi_mod.o' build.log
if cmp -s "$exe" "$old/source/bin/ramses_final3d";then exit 2;fi
RAR_QUMOND_FFT_PRECOND=1 make -C source/bin -j1 "${args[@]}" check_qumond_fixed_epoch > epoch.log 2>&1
test "$(grep -c '^PASS fixed-epoch QUMOND interface regression' epoch.log)" = 2
test "$(grep -c '^BASE_FFT_COMPARE' epoch.log)" = 8
sha256sum --status -c inputs.sha256 parents.sha256
sha256sum inputs.sha256 parents.sha256 build.log epoch.log source/bin/ramses_final3d \
   source/bin/qumond_composite.o source/bin/mpi_mod.o > artifacts.sha256
echo QUMOND_MPI_CPU_LINK_VERIFIED > COMPLETE
