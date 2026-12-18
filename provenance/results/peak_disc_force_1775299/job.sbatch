#!/bin/bash
#SBATCH --job-name=rar-disc-force
#SBATCH --partition=normal
#SBATCH --ntasks=1
#SBATCH --mem=8G
#SBATCH --time=00:20:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_force_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/peak_disc_force_%j.err
set -Eeuo pipefail
umask 077
ulimit -c 0
ulimit -s unlimited
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/peak_disc_force.sbatch")
build=$base/builds/peak_morton_1775113
(cd "$build";grep -Fxq WIDE_BUILD_VERIFIED COMPLETE;sha256sum --strict --status -c artifacts.sha256 objects.sha256 inputs.sha256)
out=$base/analysis/peak_disc_force_$SLURM_JOB_ID
mkdir "$out"
cd "$out"
cp "$0" job.sbatch
echo "$rev" > revision.txt
git -C "$repo" show "$rev:provenance/tools/peak_disc_force.py" > curves.py
for f in deep.f90 runtime200.f90;do
 git -C "$repo" show "$rev:provenance/results/peak_deep_force_1775251/$f" > "$f"
done
sed -i -e 's/cap=20000/cap=100000/' -e 's/0.5d0\*\*22/0.5d0**17/' \
 -e 's/nlevelmax<22.or.nlevelmax>24/nlevelmax<19.or.nlevelmax>21/' \
 -e 's/maxval(abs(pos-.5d0))>4\*sigma+2\*dx/any(abs(pos-.5d0)>[3d0,3d0,1d0]*sigma+2*dx)/' \
 -e '/^ mass=/c\ mass=9.27517d9/(2.77536627d11*.6736d0**2*omega_b*(100d0/.6736d0)**3)' \
 -e '/^    rho(i)=/c\    ref3=sqrt(2d0)*sigma*[1d0,1d0,.25d0]\n    rho(i)=mass*product(.5d0*(erf((pos+dx)/ref3)-erf((pos-dx)/ref3)))/m%volume(i)' \
 -e '/^ real(dp),allocatable/i real(dp)::ref3(3)' -e '/^ ! Isolated/,$d' deep.f90
cat >> deep.f90 <<'F90'
 open(11,file='plane'//trim(arg)//'.txt',status='new')
 do i=1,m%n
    pos=m%center(:,i)-.5d0
    if(m%level(i)/=nlevelmax.or.abs(pos(3))>m%width(i))cycle
    write(11,'(7(es25.16e3,1x))')pos,grad(1:2,i,1),grad(1:2,i,2)
 enddo
 close(11)
 call mpi_finalize(ierr)
end program
F90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
module load intel/compiler/2025.3.0 intel/mpi/2021.17
export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
while IFS= read -r key; do unset "$key"; done < <(compgen -e RAR_ || true)
export RAR_QUMOND_FFT_PRECOND=1
bin=$build/source/bin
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
sha256sum deep.f90 runtime200.f90 curves.py "$build"/{objects.sha256,epoch0.log} > inputs.sha256
restart=200
 mpiifx -qopenmp -O3 -fpp -I"$bin" -I"$src" -DNVECTOR=32 -DNDIM=3 -DNPRE=8 -DNENER=0 -DNVAR=18 -DSOLVER=hydro -DLONGINT -DQUADHILBERT -DOUTPUT_PARTICLE_POTENTIAL -DMORTON128 -DHDF5 -DUSE_FFTW -DPHASE0_STELLAR_ENRICHMENT -c runtime$restart.f90 -o runtime.o
 "${args[@]}"
for l in 19 20 21;do
 srun --mpi=pmi2 -n1 ./deep "$l" > "$l.log" 2>&1
 grep -q SOLVE "$l.log"
 test -s "plane$l.txt"
done
env -u LD_LIBRARY_PATH -u PYTHONOPTIMIZE -u PYTHONPATH /home/kjhan/miniconda3/bin/python -sB curves.py
sha256sum --strict --status -c inputs.sha256
sha256sum job.sbatch revision.txt deep.f90 runtime200.f90 inputs.sha256 curves.py *.log curves.tsv > artifacts.sha256
echo DISC_FORCE_MEASURED > COMPLETE
