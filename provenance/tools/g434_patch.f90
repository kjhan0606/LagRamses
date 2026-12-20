! Diagnostic link only. Add a fixed Eulerian patch after normal flagging.
subroutine patch_flag(lev,icount) bind(C,name="__wrap_flag_fine_")
  use iso_c_binding,only:c_int
  use amr_commons
  implicit none
  integer(c_int),intent(in)::lev,icount
  interface
     subroutine original(level,count) bind(C,name="__real_flag_fine_")
       import c_int
       integer(c_int),intent(in)::level,count
     end subroutine
  end interface
  integer::hits,added,previous
  call original(lev,icount)
  if(lev/=12.or.nstep_coarse<276.or.balance)return
  if(nlevelmax/=13.or.ncpu/=16.or.nexpand(12)/=0.or.nsubcycle(11)/=1)error stop 71
  if(icount/=1.or.nstep_coarse>280.or..not.use_mond.or..not.hydro)error stop 72
  call mark_patch(hits,added,previous)
  nflag=nflag+added
  ! All ranks participate before the coarser levels enforce nesting.
  call make_virtual_fine_int(flag1(1),lev)
  write(*,'(A,6(1x,I0))')'G434_PATCH_V1',nstep_coarse,lev,myid,hits,added,previous
end subroutine

subroutine mark_patch(hits,added,previous)
  use amr_commons
#include "amr_index.h"
  implicit none
  integer,intent(out)::hits,added,previous
  integer,parameter::target(3)=[1920,2036,1914]
  integer::j,g,k,i,center(3),xyz(3),d
  hits=0;added=0;previous=-1
  do j=1,active(12)%ngrid
     g=active(12)%igrid(j)
     center=nint(xg(g,1:3)*4096)
     if(any(abs(center-target)>3))cycle
     do k=1,8
        do d=1,3
           xyz(d)=center(d)+ibits(k-1,d-1,1)-1
        enddo
        if(any(abs(xyz-target)>2))cycle
        i=ICELL_OF(g,k)
        hits=hits+1
        if(all(xyz==target))previous=flag1(i)
        if(flag1(i)/=0)cycle
        flag1(i)=1
        added=added+1
     enddo
  enddo
end subroutine

subroutine patch_observe(lev)
  use amr_commons
  use hydro_commons
#include "amr_index.h"
  implicit none
  integer,intent(in)::lev
  integer,parameter::target(3)=[1920,2036,1914]
  integer::j,g,k,i,center(3),xyz(3),d,factor
  factor=2**(lev-12)
  do j=1,active(lev)%ngrid
     g=active(lev)%igrid(j)
     center=nint(xg(g,1:3)*2**lev)
     if(any(abs(center-factor*target)>factor))cycle
     do k=1,8
        i=ICELL_OF(g,k)
        if(son(i)/=0)cycle
        do d=1,3
           xyz(d)=center(d)+ibits(k-1,d-1,1)-1
        enddo
        if(any(xyz/factor/=target))cycle
        write(*,'(A,6(1x,I0),11(1x,ES25.16E3))')'G434_CELL_V1',nstep_coarse,lev,myid,xyz,aexp,uold(i,1:5),unew(i,1:5)
     enddo
  enddo
end subroutine
