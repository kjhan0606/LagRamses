#!/bin/bash
#SBATCH --job-name=rar-wave-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_stream_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_stream_build.sbatch")
root=$base/builds/paired_stream_${SLURM_JOB_ID:?}
old=$base/builds/paired_shear_1758589
(cd "$old"
 echo 'dd3b743d6db1b77d308cd48a56fe17d8d108e4794ac5588548741ecbaeabc201  inputs.sha256'|sha256sum --status -c
 sha256sum --status -c inputs.sha256)
test "$(git -C "$old/source" rev-parse HEAD)" = 227cf7dafb3ddf2ea4a24a4baa866f9d46c0b40d
(cd "$old/source"
 echo 'b0db9fc5dea34c141415b39033e41240ad226244fe7472e6f413e43185b9ad49  patch/lagRamses/amr_step.jaehyun.f90'|sha256sum --status -c
 echo '490b7f445f78892c539cc04c870d3140b6ca4f62498d81a9949067b144ed7e1a  bin/umuscl.kjhan.o'|sha256sum --status -c)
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
git -C source rev-parse HEAD > solver.txt
test "$(git -C source diff --name-only HEAD)" = patch/lagRamses/amr_step.jaehyun.f90
cmp source/patch/lagRamses/amr_step.jaehyun.f90 "$old/source/patch/lagRamses/amr_step.jaehyun.f90"
eq=patch/lagRamses/amr_step.jaehyun.f90
/home/kjhan/miniconda3/bin/python -EB - "source/$eq" <<'EDIT'
from pathlib import Path
import sys
p=Path(sys.argv[1])
s=p.read_text()
def replace(a,b):
    global s
    if s.count(a)!=1:
        raise ValueError("Unexpected source anchor "+a)
    s=s.replace(a,b)
# Only the output restriction and cover guard move from 64^3 units to 128^3.
replace('levelmin<4.or.levelmin>5','levelmin<4.or.levelmin>6')
replace('w=8**(6-lev)','w=8**(7-lev)')
replace('w/64d0','w/512d0')
replace('cover/=64','cover/=512')
p.write_text(s)
EDIT
diff -u "$old/source/$eq" "source/$eq" > shear.patch || test "$?" = 1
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
cmp "$old/source/bin/umuscl.kjhan.o" source/bin/umuscl.kjhan.o
sha256sum solver.txt shear.patch job.sbatch launch.txt revision.txt modules.txt compiler.txt build_options.txt inherited.sha256 make.log \
  regression.log sonic.log python.log source/bin/ramses_final3d "source/$eq" > inputs.sha256
echo STREAM_BUILD_READY > COMPLETE
