! Read real GRAFIC headers, then sample gas and refinement flags on selected octs.
program test_grafic_zoom_reader
  use amr_commons
  use hydro_commons, only: nvar_all,uold
  use pm_commons, only: npart,npartmax,xp,vp,mp,idp,ptypep
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer,parameter :: octs=9
  integer :: grid,child,d,cell,level,dims(3),origin(3),first(3,octs),index0(3),ierr
  character(len=16) :: option
#ifndef WITHOUTMPI
  call MPI_Init(ierr)
#endif
  myid=1;ncpu=1;cosmo=.true.;hydro=.true.;pic=.false.;filetype='grafic'
  call get_command_argument(1,option)
  read(option,*) levelmin
  call get_command_argument(2,option)
  multiple=option=='split'
  level=levelmin+1;nlevelmax=level;ncoarse=1;boxlen=1d0
  omega_b=0.04930169880390167d0
  initfile(levelmin)='base';initfile(level)='fine'
  call init_cosmo()
  dims=[n1(level),n2(level),n3(level)]
  origin=nint([xoff1(level),xoff2(level),xoff3(level)]/dxini(level))
  if(any(mod(origin,2)/=0).or.any(mod(dims,2)/=0))error stop 'test requires oct-aligned GRAFIC data'
  ! Absolute zero-based indices of the first cell of each oct.
  first=spread(origin,2,octs)
  first(:,2)=origin+2*(dims/4)
  do d=1,3
     first(d,2+d)=origin(d)-2
     first(d,5+d)=origin(d)+dims(d)
  enddo
  first(:,9)=origin+dims-2
  if(any(first<0).or.any(first+1>=2**level))error stop 'test octs must lie inside the coarse box'
  amr_block_size=16
  allocate(numbtot(1,level),active(level),xg(octs+1,3),cpu_map2(1+8*amr_block_size),son(1+8*amr_block_size))
  allocate(active(level)%igrid(octs),uold(1+8*amr_block_size,nvar_all))
  numbtot=0;numbtot(1,level)=octs;son=0;cpu_map2=-1;uold=0d0
  active(level)%ngrid=octs
  do grid=1,octs
     active(level)%igrid(grid)=grid
     xg(grid,:)=real(first(:,grid)+1,dp)/2**level
  enddo
  if(command_argument_count()==3)then
     call get_command_argument(3,option)
     if(option/='particles'.and.option/='interior-ids')error stop 'invalid test mode'
     call particle_sample()
  else
     call gas_sample()
  endif
#ifndef WITHOUTMPI
  call MPI_Finalize(ierr)
#endif
contains
  subroutine gas_sample()
    call init_flow_fine(level)
    call init_refmap_fine(level)
    do grid=1,octs
       do child=1,8
          cell=ICELL_OF(grid,child)
          do d=1,3
             index0(d)=first(d,grid)+ibits(child-1,d-1,1)
          enddo
          write(*,'(a,4(1x,i0),4(1x,es24.16))') 'GRAFIC_CELL',index0,cpu_map2(cell),uold(cell,1:4)
       enddo
    enddo
  end subroutine

  subroutine particle_sample()
    integer :: p,start,g,last,lev
    pic=.true.;ndomain=1;ordering='planar';npartmax=80
    allocate(emission(1,level),reception(1,level))
    allocate(active(levelmin)%igrid(1))
    active(levelmin)%ngrid=1;active(levelmin)%igrid(1)=octs+1
    numbtot(1,levelmin)=1
    xg(octs+1,:)=1d0/2**levelmin
    if(option=='interior-ids')then
       ! Exterior cells have refined children and produce no particles on this level.
       do g=3,8
          do child=1,8
             son(ICELL_OF(g,child))=1
          enddo
       enddo
    endif
    call init_part()
    write(*,'(a,1x,es24.16)') 'GRAFIC_VFACT',vfact(1)
    p=0
    do lev=levelmin,level
       do start=1,active(lev)%ngrid,nvector
          last=min(start+nvector-1,active(lev)%ngrid)
          do child=1,8
             do grid=start,last
                g=active(lev)%igrid(grid)
                if(son(ICELL_OF(g,child))/=0)cycle
                p=p+1
                do d=1,3
                   index0(d)=nint(xg(g,d)*2**lev)-1+ibits(child-1,d-1,1)
                enddo
                write(*,'(a,6(1x,i0),7(1x,es24.16))') 'GRAFIC_PART',lev,index0,idp(p),ptypep(p),mp(p),xp(p,:),vp(p,:)
             enddo
          enddo
       enddo
    enddo
    if(p/=npart)error stop 'unexpected particle count'
  end subroutine
end program
