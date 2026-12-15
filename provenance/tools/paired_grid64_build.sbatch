#!/bin/bash
#SBATCH --job-name=rar-grid64-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_grid64_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_grid64_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_grid64_build.sbatch")
root=$base/builds/paired_grid64_${SLURM_JOB_ID:?}
old=$base/builds/paired_sonic_1758169
medium=$base/builds/paired_mesh_1758414
parent=$base/analysis/qumond_parent_spectra_1757442
archive=$base/initial_conditions/qumond_lcdm_grafic_z49_n256_1260246
(cd "$old"
 echo 'fff6510d1cbf22764a620d2156a4866fe39eec99220a9eb6e69d00eb77a374af  inputs.sha256'|sha256sum --status -c
 sha256sum --status -c inputs.sha256)
(cd "$parent"
 echo '02d98f0ec223db1a80dcf2d6b2e86fa0294b5fdbc7572b92cca052ec89e1d319  artifacts.sha256' | sha256sum --status -c
 sha256sum --status -c artifacts.sha256 cdm.sha256 archive.sha256)
(cd "$medium";echo '40cfce8115754ba2e2273f3388e45536f3d079147ec870835db4a14133227baa  inputs.sha256'|sha256sum --status -c
 sha256sum --status -c inputs.sha256 paired_inputs.sha256)
git -C "$repo" diff --quiet c93b6519 "$rev" -- . ':(exclude)provenance'
mkdir "$root"
cd "$root"
free=$(df -B1 --output=avail "$base"|tail -1)
test "$free" -gt 4563402752
mkdir execution
trap 'if [[ ! -f COMPLETE ]]; then touch REVIEW_REQUIRED;fi' EXIT
cp "$0" job.sbatch
echo "job=$SLURM_JOB_ID runner=$rev free_bytes=$free" > launch.txt
echo "$rev" > revision.txt
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONPATH PYTHONOPTIMIZE
# Preserve timestamps of unchanged objects from the isolated parent build.
cp -a "$old/source" source
git -C source checkout -q --detach "$rev"
test "$(git -C source diff --name-only HEAD)" = patch/lagRamses/amr_step.jaehyun.f90
cmp source/patch/lagRamses/amr_step.jaehyun.f90 "$old/source/patch/lagRamses/amr_step.jaehyun.f90"
# Only the volume restriction and two-level diagnostic guard change.
eq=patch/lagRamses/amr_step.jaehyun.f90
sed -i -e 's/levelmin\/=4.or.nlevelmax\/=5/levelmin\/=6.or.nlevelmax\/=7/' \
    -e 's/do lev=4,5/do lev=6,7/' -e 's/w=8\*\*(5-lev)/w=8**(7-lev)/' \
    -e 's|w/8d0|w/512d0|' -e 's|cover/=8|cover/=512|' "source/$eq"
diff -u "$old/source/$eq" "source/$eq" > restriction.patch || test "$?" = 1
test "$(grep -c '^+ ' restriction.patch)" = 5
grep -Fq 'cover/=512' "source/$eq"
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90
tools=$root/source/provenance/tools
source "$tools/rar_uniform_cpu_build.sh"
module -t list > modules.txt 2>&1
mpiifx --version > compiler.txt
cmp build_options.txt "$old/build_options.txt"
sha256sum source/bin/*.o > inherited.sha256
make -C source/bin -j1 "${args[@]}" > make.log 2>&1
for file in lagRamses/amr_step.jaehyun;do
    grep -Fq " -c ../patch/$file.f90" make.log
done
make -C source/bin -j1 "${args[@]}" check_sonic_slope > sonic.log 2>&1
grep -Fq 'PASS 3D minmod sound speed slope checks' sonic.log
if cmp -s "$exe" "$old/source/bin/ramses_final3d";then exit 1;fi
make -C source/bin -j1 "${args[@]}" check_qumond_fixed_epoch > regression.log 2>&1
grep -Fq 'PASS weak contrast and direct compatibility guard' regression.log
(cd "$tools"; env -u LD_LIBRARY_PATH PYTHONPATH="$root/source/tests" "$python" -B -m unittest discover -v -p 'test_paired_*.py') > python.log 2>&1
env -u LD_LIBRARY_PATH "$python" -B "$tools/paired_grid64_ic.py" "$archive" "$parent" "$medium" > grid.log 2>&1
(cd "$parent";sha256sum --status -c artifacts.sha256 cdm.sha256 archive.sha256)
sha256sum paired/{lcdm,qumond}/ic{6,7}/ic_* > paired_inputs.sha256
test "$(wc -l < paired_inputs.sha256)" = 32
sha256sum paired_inputs.sha256 grids.json grid.log restriction.patch job.sbatch launch.txt revision.txt modules.txt compiler.txt build_options.txt inherited.sha256 make.log \
  regression.log sonic.log python.log source/bin/ramses_final3d source/patch/lagRamses/{amr_step.jaehyun,read_hydro_params}.f90 \
  source/patch/cuRamses/umuscl.kjhan.f90 source/tests/test_sonic_slope.f90 > inputs.sha256
echo GRID64_BUILD_AND_IC_READY > COMPLETE
