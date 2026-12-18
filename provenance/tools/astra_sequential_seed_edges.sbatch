#!/bin/bash
#SBATCH --job-name=rar-seq-edges
#SBATCH --partition=normal
#SBATCH --ntasks=4
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=00:05:00
#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/astra_sequential_seed_edges_%j.out
#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/astra_sequential_seed_edges_%j.err
set -Eeuo pipefail
umask 077
base=/gpfs/kjhan/RAR_QUMOND
repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
rev=$1
cmp "$0" <(git -C "$repo" show "$rev:provenance/tools/astra_sequential_seed_edges.sbatch")
out=$base/analysis/astra_sequential_seed_edges_$SLURM_JOB_ID
mkdir "$out";cd "$out"
test "$(df -B1 --output=avail .|tail -1)" -gt 134217728
echo 'Extracted MPI selection only. No evolution, IC, dump, or backup. Budget 64 MiB.' > policy.txt
echo "$rev" > revision.txt
cp "$0" job.sbatch
git -C "$repo" show "$rev:patch/lagRamses/sink_particle.kjhan.f90" > sink.f90
cmp sink.f90 "$base/builds/astra_sequential_seed_build_1781718/source/patch/lagRamses/sink_particle.kjhan.f90"
cat > edge.f90 <<'F90'
program edge
  use mpi
  implicit none
  integer,parameter::dp=kind(1.d0),nsink=1,ilevel=5
  integer::i,j,isink,myid,winner,ntot_tmp,nstep_coarse,rank,ncpu,info,k,count
  integer::flag_tmp(4),keep(4),owner(4)
  real(dp)::x_tmp(4,3),dens_tmp(4),xsink(1,3),x,y,z,dxx,dyy,dzz,dr_sink
  real(dp),parameter::x_half=.5d0,y_half=.5d0,z_half=.5d0,x_box=1d0,y_box=1d0,z_box=1d0,rmax_sink2=.05d0**2
  logical::ok(4),qh_sequential_seed=.true.
  call MPI_Init(info)
  call MPI_Comm_size(MPI_COMM_WORLD,ncpu,info)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,info)
  if(ncpu/=4)call qumond_history_abort()
  myid=rank+1
  xsink(1,:)=[.99d0,.5d0,.5d0]
  do nstep_coarse=0,3
     k=mod(rank+nstep_coarse,4)+1
     x=.4d0;y=.4d0;z=.4d0
     if(k==1)x=.5d0
     if(k==2)y=.5d0
     if(k==3)z=.5d0
     if(k==4.or.nstep_coarse==3)then
        x=.01d0;y=.5d0;z=.5d0
     endif
     i=myid
     ok=.true.
F90
sed -n '/^             do isink=1,nsink$/,/^             enddo$/p' sink.f90 >> edge.f90
cat >> edge.f90 <<'F90'
     call MPI_Allgather(merge(1,0,ok(i)),1,MPI_INTEGER,keep,1,MPI_INTEGER,MPI_COMM_WORLD,info)
     ntot_tmp=sum(keep)
     if(ntot_tmp/=merge(0,3,nstep_coarse==3))call qumond_history_abort()
     i=sum(keep(:myid))
     x_tmp=0d0;dens_tmp=0d0;flag_tmp=0;owner=0
     if(ok(myid))then
        x_tmp(i,:)=[x,y,z]
        dens_tmp(i)=1d0
        flag_tmp(i)=1
        owner(i)=k
     endif
     call MPI_Allreduce(MPI_IN_PLACE,x_tmp,12,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
     call MPI_Allreduce(MPI_IN_PLACE,dens_tmp,4,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
     call MPI_Allreduce(MPI_IN_PLACE,flag_tmp,4,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
     call MPI_Allreduce(MPI_IN_PLACE,owner,4,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
F90
sed -n '/^  if(qh_sequential_seed.and.ntot_tmp>0)then$/,/^  endif$/p' sink.f90 >> edge.f90
cat >> edge.f90 <<'F90'
     if(sum(flag_tmp)/=min(ntot_tmp,1))call qumond_history_abort()
     if(sum(flag_tmp*owner)/=merge(0,3,ntot_tmp==0))call qumond_history_abort()
     count=0
     if(ok(myid))count=flag_tmp(sum(keep(:myid)))
     call MPI_Allreduce(MPI_IN_PLACE,count,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
     if(count/=min(ntot_tmp,1))call qumond_history_abort()
  enddo
  if(rank==0)write(*,*)'PASS periodic exclusion, empty roster of candidates and tied sites'
  call MPI_Finalize(info)
contains
  subroutine qumond_history_abort()
    integer::ierr
    call MPI_Abort(MPI_COMM_WORLD,11,ierr)
    error stop 11
  end subroutine
end program
F90
module purge
module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2 intel/compiler/2025.3.0 intel/mpi/2021.17
export OMP_NUM_THREADS=1 I_MPI_FABRICS=shm:ofi I_MPI_OFI_PROVIDER=tcp I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
mpiifx -O0 -check bounds edge.f90 -o edge
srun --mpi=pmi2 --ntasks=4 --cpu-bind=cores ./edge > test.log
grep -q 'PASS periodic' test.log
test "$(grep -c RAR_SEQUENTIAL_SITE_V1 test.log)" = 3
sha256sum revision.txt policy.txt job.sbatch sink.f90 edge.f90 edge test.log > artifacts.sha256
echo EXTRACTED_SELECTION_MPI_VERIFIED > COMPLETE
