! Diagnostic inserted only in the two isolated CPU builds for the L14 pilot.
! Data layout is little-endian. The first record contains a, L [cm], t [s].
! Each sample then has 3 int32 indices, gas density and 3 acceleration
! components in code units. Sample whole octets at fixed L13 residues.
subroutine rar_initial_force_sample()
  use amr_commons
  use hydro_commons
  use poisson_commons
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  character(len=64)::file
  integer::u,i,ig,ind,cell,axis,parent(3),xyz(3),nsamp
  real(dp)::length_unit,time_unit,den_unit,vel_unit,nh_unit,temp_unit,origin(3)
  if(levelmin/=8.or.boxlen/=1.or..not.cosmo.or..not.hydro.or.nrestart/=0)error stop 'unexpected force sample'
  if(abs(aexp-.01_dp)>1.e-8_dp.or.storage_size(1)/=32.or.storage_size(aexp)/=64)error stop 'sample units'
  origin=[icoarse_min,jcoarse_min,kcoarse_min]
  call units(length_unit,time_unit,den_unit,vel_unit,nh_unit,temp_unit)
  write(file,'("initial_force_",I5.5,".bin")')myid
  open(newunit=u,file=trim(file),form='unformatted',access='stream',action='write',status='new')
  write(u)aexp,length_unit,time_unit
  nsamp=0
  do i=1,active(14)%ngrid
     ig=active(14)%igrid(i)
     parent=floor((xg(ig,1:3)-origin)*8192._dp)
     if(any(modulo(parent,4)/=[1,2,0]))cycle
     do ind=1,twotondim
        cell=ICELL_OF(ig,ind)
        if(son(cell)/=0)error stop 'nonleaf L14 sample'
        do axis=1,3
           xyz(axis)=2*parent(axis)+ibits(ind-1,axis-1,1)
        enddo
        if(any(xyz<0).or.any(xyz>=16384))error stop 'sample outside box'
        if(.not.all(ieee_is_finite([uold(cell,1),f(cell,1:3)])).or.uold(cell,1)<=0)error stop 'invalid force'
        write(u)xyz,uold(cell,1),f(cell,1:3)
        nsamp=nsamp+1
     enddo
  enddo
  close(u)
  write(*,'(A,2(1X,I0))')'RAR_INITIAL_FORCE_SAMPLE_V1',myid,nsamp
end subroutine rar_initial_force_sample
