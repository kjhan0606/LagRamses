#!/bin/bash
#SBATCH --job-name=rar-sonic-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_sonic_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_sonic_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_sonic_build.sbatch")
root=$base/builds/paired_sonic_${SLURM_JOB_ID:?}
old=$base/runs/paired_growth_from_1757679
(cd "$old"
 echo '17289c127515833ca9bc7e9767c02a82b4142ede4302f96650d90ecaeeb82d30  inputs.sha256'|sha256sum --status -c
 sha256sum --status -c inputs.sha256)
git -C "$repo" diff --quiet 6dd3c97d "$rev" -- . ':(exclude)provenance' ':(exclude)tests' \
    ':(exclude)bin/Makefile' ':(exclude)patch/cuRamses/umuscl.kjhan.f90' ':(exclude)patch/lagRamses/read_hydro_params.f90'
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
git -C source apply "$root/source/provenance/tools/paired_sonic.patch"
grep -Fq 'nstep_coarse>0.and.mod(nstep_coarse,foutput)==0' source/patch/lagRamses/amr_step.jaehyun.f90
tools=$root/source/provenance/tools
source "$tools/rar_uniform_cpu_build.sh"
module -t list > modules.txt 2>&1
mpiifx --version > compiler.txt
cmp build_options.txt "$old/build_options.txt"
sha256sum source/bin/*.o > inherited.sha256
make -C source/bin -j1 "${args[@]}" > make.log 2>&1
for file in lagRamses/amr_step.jaehyun lagRamses/read_hydro_params cuRamses/umuscl.kjhan;do
    grep -Fq " -c ../patch/$file.f90" make.log
done
make -C source/bin -j1 "${args[@]}" check_sonic_slope > sonic.log 2>&1
grep -Fq 'PASS 3D minmod sound speed slope checks' sonic.log
if cmp -s "$exe" "$old/source/bin/ramses_final3d";then exit 1;fi
make -C source/bin -j1 "${args[@]}" check_qumond_fixed_epoch > regression.log 2>&1
grep -Fq 'PASS weak contrast and direct compatibility guard' regression.log
(cd "$tools"; env -u LD_LIBRARY_PATH PYTHONPATH="$root/source/tests" "$python" -B -m unittest discover -v -p 'test_paired_*.py') > python.log 2>&1
sha256sum job.sbatch launch.txt revision.txt modules.txt compiler.txt build_options.txt inherited.sha256 make.log \
  regression.log sonic.log python.log source/bin/ramses_final3d source/patch/lagRamses/{amr_step.jaehyun,read_hydro_params}.f90 \
  source/patch/cuRamses/umuscl.kjhan.f90 source/tests/test_sonic_slope.f90 > inputs.sha256
echo SONIC_BUILD_TESTS_PASSED > COMPLETE
