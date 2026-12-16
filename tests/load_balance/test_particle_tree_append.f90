program test_particle_tree_append
  use amr_parameters
  use amr_commons
  use pm_commons
  use amr_index, only: icell_of
  implicit none
  integer::i,mode

  ngridmax=9
  amr_block_size=ngridmax
  ncoarse=0
  nlevelmax=2
  ncpu=1
  myid=1
  boxlen=1.0d0
  allocate(xg(ngridmax,ndim),son(twotondim*ngridmax))
  allocate(xp(4,ndim),headp(ngridmax),tailp(ngridmax),numbp(ngridmax))
  allocate(nextp(4),prevp(4))
  allocate(numbtot(1,2),active(2),reception(1,2))
  numbtot(1,1)=1
  numbtot(1,2)=8
  active(1)%ngrid=1
  active(2)%ngrid=8
  allocate(active(1)%igrid(1),active(2)%igrid(8))
  active(1)%igrid=(/1/)
  active(2)%igrid=(/2,3,4,5,6,7,8,9/)
  reception(1,1)%ngrid=0
  reception(1,2)%ngrid=0
  xg=0.5d0
  son=0
  do i=1,twotondim
     son(icell_of(1,i))=i+1
  end do

  do mode=0,1
     particle_tree_fast_relink=mode==1
     particle_tree_fast_relink_maxlevel=4
     headp=0
     tailp=0
     numbp=0
     nextp=0
     prevp=0
     xp=0.25d0
     xp(3,1)=0.75d0

     ! A stale child list is discarded only by the first normal descent.
     headp(2)=4
     tailp(2)=4
     numbp(2)=1
     headp(1)=1
     tailp(1)=1
     numbp(1)=1
     call kill_tree_fine(1)
     call assert_list('first child after reset',2,(/1/),1)
     call assert_list('parent after first descent',1,(/0/),0)

     ! Model particles 2 and 3 arriving from MPI on the parent. Particle 2
     ! shares an already populated child and particle 3 uses another child.
     headp(1)=2
     tailp(1)=3
     numbp(1)=2
     nextp(2)=3
     prevp(2)=0
     nextp(3)=0
     prevp(3)=2
     call kill_tree_fine_append(1)
     call assert_list('child preserved and appended',2,(/1,2/),2)
     call assert_list('second child receives particle',3,(/3/),1)
     call assert_list('parent after append descent',1,(/0/),0)
     if(sum(numbp)/=3)error stop 'particle count changed'
  end do
  write(*,*) 'PASS: reset and append particle-tree descent'

contains
  subroutine assert_list(label,grid,expected,nexpected)
    character(len=*),intent(in)::label
    integer,intent(in)::grid,nexpected
    integer,dimension(:),intent(in)::expected
    integer::j,ip,last
    if(numbp(grid)/=nexpected)then
       write(*,*) trim(label),' count ',numbp(grid),' expected ',nexpected
       error stop 1
    endif
    ip=headp(grid)
    last=0
    do j=1,nexpected
       if(ip/=expected(j).or.prevp(ip)/=last)then
          write(*,*) trim(label),' broken link at ',j
          error stop 1
       endif
       last=ip
       ip=nextp(ip)
    enddo
    if(ip/=0.or.tailp(grid)/=last)error stop 'bad list terminator'
  end subroutine assert_list
end program test_particle_tree_append
