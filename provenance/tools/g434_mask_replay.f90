! Exercise the actual diagnostic AMR marker on a manufactured volume
! enclosing all selected parents, including unmarked cells on its edge.
program replay
  use expansion_mask
#include "amr_index.h"
  implicit none
  integer::g,k,d,hits,added,previous,xyz(3),x,y,z
  integer,parameter::ng=8**3
  character(128)::path
  call get_command_argument(1,path)
  nstep_coarse=280
  ncoarse=1
  amr_block_size=8
  allocate(active(12),xg(ng,3),flag1(ncoarse+8*ng))
  allocate(active(12)%igrid(ng))
  active(12)%ngrid=ng
  flag1=0
  g=0
  do x=1913,1927,2
     do y=2029,2043,2
        do z=1907,1921,2
           g=g+1
           xg(g,:)=[x,y,z]/4096.d0
           active(12)%igrid(g)=g
        enddo
     enddo
  enddo
  if(path/='empty')call restore_expansion(trim(path),nstep_coarse)
  if(sample_step/=-1)error stop 181
  ! The archived transport at 280 selected zero NEW centres on all ranks.
  sample_step=nstep_coarse
  call mark_union(hits,added,previous)
  if(hits/=added.or.added/=sum(flag1))error stop 182
  write(*,'(4(I0,1x))')ncenter,hits,added,previous
  do g=1,ng
     do k=1,8
        if(flag1(ICELL_OF(g,k))==0)cycle
        do d=1,3
           xyz(d)=nint(xg(g,d)*4096)+ibits(k-1,d-1,1)-1
        enddo
        write(*,'(3(I0,1x))')xyz
     enddo
  enddo
end program
