#!/bin/bash
#SBATCH --job-name=rar-fft-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_fft_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_fft_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_fft_build.sbatch")
old=$base/builds/paired_grid64_1758659
root=$base/builds/paired_fft_${SLURM_JOB_ID:?}
(cd "$old"
 grep -Fxq GRID64_BUILD_AND_IC_READY COMPLETE
 echo 'c0b01a8ec7f414aedb01185ef48641b678cb0079109b3ba24abcb928cda9d70b  inputs.sha256'|sha256sum --status -c
 sha256sum --status -c inputs.sha256 paired_inputs.sha256)
change=patch/lagRamses
test "$(git -C "$old/source" rev-parse HEAD)" = 3050ba5849fe64672bd9d564321e8b1ed336878e
git -C "$repo" diff --quiet 3050ba58 "$rev" -- . ':(exclude)provenance' \
 ':(exclude)patch/lagRamses/qumond_composite.f90' ':(exclude)patch/lagRamses/qumond_composite_runtime.f90' \
 ':(exclude)tests/test_qumond_fixed_epoch.f90'
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 6442450944
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "Isolated CPU build and analytic tests only. No evolution, dumps or raw IC copy." > policy.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
for key in ${!RAR_@};do unset "$key";done
cp -a "$old/source" source
git -C source checkout -q --detach "$rev"
test "$(git -C source diff --name-only HEAD)" = "$change/amr_step.jaehyun.f90"
cmp "source/$change/amr_step.jaehyun.f90" "$old/source/$change/amr_step.jaehyun.f90"
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "source/$change/amr_step.jaehyun.f90"
cp "$old/restriction.patch" .
source source/provenance/tools/rar_uniform_cpu_build.sh
module -t list > modules.txt 2>&1
mpiifx --version > compiler.txt
for f in build_options.txt modules.txt compiler.txt;do cmp "$f" "$old/$f";done
sha256sum source/bin/*.o > inherited.sha256
make -C source/bin -j1 "${args[@]}" > make.log 2>&1
for f in qumond_composite poisson_commons qumond_composite_runtime;do
 grep -Fq " -c ../$change/$f.f90" make.log
done
test -x "$exe"
if cmp -s "$exe" "$old/source/bin/ramses_final3d";then exit 1;fi
for k in 0 1;do
   RAR_QUMOND_FFT_PRECOND=$k make -C source/bin -j1 "${args[@]}" check_qumond_fixed_epoch > epoch$k.log 2>&1
   test "$(grep -c '^PASS three-level frozen publication' epoch$k.log)" = 2
   test "$(grep -c '^PASS fixed-epoch QUMOND interface regression' epoch$k.log)" = 2
   test "$(grep -c '^BASE_FFT_COMPARE' epoch$k.log)" = 8
done
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 epoch1.log
if grep -Fq RAR_QUMOND_FFT_PRECOND_V1 epoch0.log;then exit 1;fi
sha256sum job.sbatch revision.txt policy.txt inherited.sha256 build_options.txt compiler.txt modules.txt make.log \
   epoch*.log restriction.patch source/bin/{ramses_final3d,test_qumond_fixed_epoch} \
   source/patch/lagRamses/{amr_step.jaehyun,qumond_composite,qumond_composite_runtime}.f90 \
   source/tests/test_qumond_fixed_epoch.f90 > inputs.sha256
sha256sum -c --status inputs.sha256
echo FFT_BUILD_VERIFIED > COMPLETE
