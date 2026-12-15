#!/bin/bash
#SBATCH --job-name=rar-fft128-ic
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=00:35:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_fft128_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_fft128_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=${1:?revision}
test "$(git -C "$repo" rev-parse --verify "$rev^{commit}")" = "$rev"
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_fft128_build.sbatch")
# The only edits to the solver change the two levels and their volume weights
# in the 16-cubed diagnostic writer. No time integration in this job.
old=$base/builds/paired_fft_1760792
parent=$base/runs/paired_dense_1760211
src=$base/analysis/parent_signs_1759162
root=$base/builds/paired_fft128_${SLURM_JOB_ID:?}
check() {
    (cd "$old"
     grep -Fxq FFT_BUILD_VERIFIED COMPLETE
     echo 'b61d08e9f1108550671758dd36f12c2314b23e420fd2e9c8769d1dc0223f4cb3  inputs.sha256'|sha256sum --status -c
     sha256sum -c --status inputs.sha256)
    (cd "$parent"
     grep -Fxq DENSE_INPUTS_ONLY COMPLETE
     echo '586ac19dedcab475a96f55ee77f9b63301bca79e844b418faaf221362b8cc249  stage.sha256'|sha256sum -c --status
     sha256sum -c --status stage.sha256 fields.sha256)
    (cd "$src"
     echo 'c2ae413ef398204bb8e1d825b63ac57146fb3182efcd7bf503f1fd7a756004f4  artifacts.sha256'|sha256sum -c --status
     sha256sum -c --status artifacts.sha256 inputs.sha256 data.sha256 archive.sha256)
}
check
solver=$(cat "$old/revision.txt")
test "$solver" = 8e0319abfdea32c20414e68d004b35db7141b0ae
git -C "$repo" diff --quiet "$solver" "$rev" -- . ':(exclude)provenance'
test "$(df -B1 --output=avail "$base"|tail -1)" -gt 8589934592
mkdir "$root"
cd "$root"
trap 'touch FAILED' ERR
cp "$0" job.sbatch
echo "$rev" > revision.txt
echo "$solver" > solver.txt
echo "Fixed z49 gas at cutoff 15. 128 cubed with a central level 8 patch. ICs under 400 MiB. Build and analytic checks only, no snapshots." > policy.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
for key in ${!RAR_@};do unset "$key";done
for f in paired_dense_ic paired_parent_ic paired_parent_cic lcdm_parent_source lcdm_g434_music_replay qumond_noise_replay qumond_parent_spectra;do
    git -C "$repo" show "$rev:provenance/tools/$f.py" > "$f.py"
done
env -u LD_LIBRARY_PATH /home/kjhan/miniconda3/bin/python -EB paired_dense_ic.py "$base" 15 7
for f in ic_deltab ic_velbx ic_velby ic_velbz;do
    cmp "7/ic7/$f" "$parent/6/ic7/$f"
done
cmp sphere.txt "$parent/sphere.txt"
sha256sum 7/ic?/ic_* > fields.sha256
test "$(wc -l < fields.sha256)" = 10
cp -a "$old/source" source
eq=patch/lagRamses/amr_step.jaehyun.f90
test "$(git -C source rev-parse HEAD)" = "$solver"
test "$(git -C source diff --name-only HEAD)" = "$eq"
cmp source/$eq "$old/source/$eq"
sed -i -e 's|levelmin/=6.or.nlevelmax/=7|levelmin/=7.or.nlevelmax/=8|' \
    -e 's/do lev=6,7/do lev=7,8/' -e 's/w=8\*\*(7-lev)/w=8**(8-lev)/' \
    -e 's|w/512d0|w/4096d0|' -e 's|cover/=512|cover/=4096|' "source/$eq"
diff -u "$old/source/$eq" "source/$eq" > increment.patch || test "$?" = 1
test "$(grep -c '^+ ' increment.patch)" = 5
git -C source diff HEAD -- "$eq" > restriction.patch
grep -Fq 'cover/=4096' "source/$eq"
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' "source/$eq"
source source/provenance/tools/rar_uniform_cpu_build.sh
module -t list > modules.txt 2>&1
mpiifx --version > compiler.txt
for f in build_options.txt modules.txt compiler.txt;do cmp "$f" "$old/$f";done
sha256sum source/bin/*.o > inherited.sha256
make -C source/bin -j1 "${args[@]}" > make.log 2>&1
grep -Fq " -c ../$eq" make.log
test -x "$exe"
if cmp -s "$exe" "$old/source/bin/ramses_final3d";then exit 1;fi
for f in qumond_composite qumond_composite_runtime;do
    cmp "source/bin/$f.o" "$old/source/bin/$f.o"
done
RAR_QUMOND_FFT_PRECOND=1 make -C source/bin -j1 "${args[@]}" check_qumond_fixed_epoch > epoch.log 2>&1
test "$(grep -c '^PASS fixed-epoch QUMOND interface regression' epoch.log)" = 2
test "$(grep -c '^BASE_FFT_COMPARE' epoch.log)" = 8
grep -Fq RAR_QUMOND_FFT_PRECOND_V1 epoch.log
check
sha256sum "$parent"/{stage,fields}.sha256 "$src"/artifacts.sha256 "$old"/inputs.sha256 > parents.sha256
sha256sum job.sbatch *.txt *.py *.patch dense.json fields.sha256 parents.sha256 inherited.sha256 make.log epoch.log \
  source/bin/ramses_final3d source/$eq source/bin/qumond_composite{,_runtime}.o > inputs.sha256
sha256sum -c --status inputs.sha256 fields.sha256 parents.sha256
echo FFT128_BUILD_AND_IC_READY > COMPLETE
