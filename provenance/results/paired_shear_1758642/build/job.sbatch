#!/bin/bash
#SBATCH --job-name=rar-shear-build
#SBATCH --partition=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=00:40:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/paired_shear_build_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/paired_shear_build_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
base=/gpfs/kjhan/RAR_QUMOND
rev=${1:?full commit}
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/paired_shear_build.sbatch")
root=$base/builds/paired_shear_${SLURM_JOB_ID:?}
old=$base/builds/paired_mesh_1758414
(cd "$old"
 echo '40cfce8115754ba2e2273f3388e45536f3d079147ec870835db4a14133227baa  inputs.sha256'|sha256sum --status -c
 sha256sum --status -c inputs.sha256)
git -C "$repo" diff --quiet fc34bcbd "$rev" -- . ':(exclude)provenance'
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
# The common 16^3 diagnostic accumulates in units of 64^3 cells.
replace('levelmin/=5.or.nlevelmax/=6','levelmin<4.or.levelmin>5.or.nlevelmax/=levelmin+1')
replace('       do lev=5,6','       do lev=levelmin,nlevelmax')
replace('real(key,dp),cell(1),therm','real(key,dp),cell(1),therm,cell(2:4)')
replace('\n     call force_fine(ilevel,icount)\n',"""
     call force_fine(ilevel,icount)
     block
       integer :: ig,g,j,id
       if(gravity_type/=1.or.any(gravity_params(1:3)/=0d0).or.pic.or.use_mond)error stop 'shear guard'
       do ig=1,active(ilevel)%ngrid
          g=active(ilevel)%igrid(ig)
          do j=1,8
             id=ICELL_OF(g,j)
             if(any(f(id,1:3)/=0d0))error stop 'nonzero shear force'
          enddo
       enddo
       write(*,'(a,3(1x,i0))') 'RAR_SHEAR_ZERO',nstep_coarse,ilevel,8*active(ilevel)%ngrid
     end block
""")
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
sha256sum shear.patch job.sbatch launch.txt revision.txt modules.txt compiler.txt build_options.txt inherited.sha256 make.log \
  regression.log sonic.log python.log source/bin/ramses_final3d "source/$eq" > inputs.sha256
echo SHEAR_BUILD_READY > COMPLETE
