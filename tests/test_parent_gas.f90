! One-rank reader test. No adaptive loop, gravity, particle load or dump.
program test_parent_gas
  use amr_commons
  use hydro_commons, only: nvar_all,uold
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  character(len=16) :: branch,arg
  character(len=9),parameter :: names(4)=[character(len=9)::'ic_deltab','ic_velbx','ic_velby','ic_velbz']
  integer :: ierr,n,ng,g,i,j,k,c,idx,slot,unit(4),dims(3),floors
  real(sp) :: header(9),ref(9)
  real(sp),allocatable :: plane(:,:,:)
  real(dp) :: unit_v,rho,expected(4),err(4),worst(4),raw(4),om
#ifndef WITHOUTMPI
  call MPI_Init(ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,i,ierr)
  if(i/=1)error stop 'one rank required'
#endif
  call get_command_argument(1,branch)
  call get_command_argument(2,arg)
  read(arg,*)levelmin
  if(levelmin/=3.and.levelmin/=8)error stop 'expected fixture or parent'
  if(branch/='qumond'.and.branch/='lcdm')error stop 'unknown branch'
  n=2**levelmin
  myid=1; ncpu=1; ncoarse=1; nlevelmax=levelmin; boxlen=1.d0
  cosmo=.true.; hydro=.true.; pic=.false.; multiple=.false.
  use_mond=branch=='qumond'; mond_type=1
  filetype='grafic'; initfile(levelmin)='base'
  omega_b=real(0.0493017_sp,dp)
  om=merge(omega_b,real(.315_sp,dp),use_mond)
  call init_cosmo()
  if(dfact(levelmin)/=1.d0.or.aexp/=astart(levelmin))error stop 'epoch mismatch'
  ng=(n/2)**3
  amr_block_size=16
  allocate(numbtot(1,levelmin),active(levelmin),xg(ng,3),son(1+n**3),uold(1+n**3,nvar_all))
  allocate(active(levelmin)%igrid(ng))
  numbtot=0; numbtot(1,levelmin)=ng; son=0; uold=0.d0
  active(levelmin)%ngrid=ng
  g=0
  do k=1,n,2
     do j=1,n,2
        do i=1,n,2
           g=g+1
           active(levelmin)%igrid(g)=g
           xg(g,:)=real([i,j,k],dp)/n
        enddo
     enddo
  enddo
  call init_flow_fine(levelmin)
  allocate(plane(n,n,4))
  do slot=1,4
     open(newunit=unit(slot),file='base/'//trim(names(slot)),form='unformatted',status='old',action='read')
     read(unit(slot))dims,header
     if(slot==1)ref=header
     if(any(dims/=n).or.any(header/=ref).or..not.all(ieee_is_finite(header)))error stop 'inconsistent header'
  enddo
  if(any(ref(2:4)/=0).or.ref(5)/=.02_sp.or.ref(6)/=om.or.ref(9)/=omega_b)error stop 'wrong gas inventory'
  if(ref(8)/=67.36_sp.or.ref(1)<=0.or.abs(ref(7)-(1.d0-om))>1.d-6)error stop 'wrong background'
  unit_v=real(ref(8),dp)*ref(1)*n/ref(5)
  worst=0.d0; floors=0
  do k=0,n-1
     do slot=1,4
        read(unit(slot))plane(:,:,slot)
     enddo
     do j=0,n-1
        do i=0,n-1
           g=1+i/2+(n/2)*(j/2+(n/2)*(k/2))
           c=1+mod(i,2)+2*mod(j,2)+4*mod(k,2)
           idx=ICELL_OF(g,c)
           raw=plane(i+1,j+1,:)
           if(1.d0+raw(1)<real(.1_sp,dp))floors=floors+1
           rho=max(1.d0+raw(1),real(.1_sp,dp))*ref(9)/ref(6)
           expected=[rho,rho*raw(2:4)/unit_v]
           err=abs(uold(idx,1:4)-expected)
           if(.not.all(ieee_is_finite(err)).or.any(err>1.d-22+2.d-12*abs(expected)))then
              write(*,*)'Mismatch',i,j,k,uold(idx,1:4),expected
              error stop 'gas conversion'
           endif
           worst=max(worst,err)
        enddo
     enddo
  enddo
  do slot=1,4
     close(unit(slot))
  enddo
  write(*,'(a,1x,a,2(1x,i0),5(1x,es24.16))')'PARENT_GAS_PASS',trim(branch),n**3,floors,unit_v,worst
#ifndef WITHOUTMPI
  call MPI_Finalize(ierr)
#endif
end program
