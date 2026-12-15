
! Group 434 only. At base cooling, L9 and finer child lists have
! been concatenated up to L9. The base list is still disjoint.
subroutine rar_tree_census(label)
  use amr_commons
  use pm_commons
#include "amr_index.h"
  implicit none
  character(len=*),intent(in)::label
  integer,allocatable::r_owner(:),r_expect(:)
  integer::l,k,g,p,j,u,c,m,rar_prior_slot,ip
  integer(kind=8)::stat(10,8:13)
  if(levelmin/=8.or.nlevelmax/=13)error stop 'Unexpected G434 tree'
  allocate(r_owner(ngridmax),r_expect(size(idp)))
  r_owner=0
  r_expect=0
  stat=0
  do l=8,13
     do k=1,active(l)%ngrid
        g=active(l)%igrid(k)
        if(r_owner(g)/=0)error stop 'Duplicate active grid'
        r_owner(g)=l
     enddo
     do ip=1,ncpu
        if(ip==myid)cycle
        do k=1,reception(ip,l)%ngrid
           g=reception(ip,l)%igrid(k)
           if(r_owner(g)/=0)error stop 'Duplicate reception grid'
           r_owner(g)=-l
        enddo
     enddo
  enddo
  do l=13,8,-1
     do k=1,active(l)%ngrid
        g=active(l)%igrid(k)
        p=headp(g)
        rar_prior_slot=0
        do j=1,numbp(g)
           if(p<1.or.p>size(idp))then
              stat(5,l)=stat(5,l)+1
              exit
           endif
           if(j>1.and.prevp(p)/=rar_prior_slot)stat(6,l)=stat(6,l)+1
           if(j==numbp(g).and.p/=tailp(g))stat(7,l)=stat(7,l)+1
           if(r_expect(p)==0)then
              stat(1,l)=stat(1,l)+1
           else if(r_expect(p)==g)then
              stat(2,l)=stat(2,l)+1
           else
              stat(4,l)=stat(4,l)+1
           endif
           r_expect(p)=-1
           u=g
           do m=l-1,9,-1
              c=father(u)
              if(c<=ncoarse.or.c>size(son))then
                 stat(8,l)=stat(8,l)+1
                 exit
              endif
              if(son(c)/=u)then
                 stat(8,l)=stat(8,l)+1
                 exit
              endif
              u=IGRID_OF(c)
              if(u<1.or.u>ngridmax)then
                 stat(8,l)=stat(8,l)+1
                 exit
              endif
              if(r_owner(u)==m)then
                 r_expect(p)=u
                 exit
              else if(r_owner(u)==-m)then
                 stat(3,m)=stat(3,m)+1
              else
                 stat(9,l)=stat(9,l)+1
                 exit
              endif
           enddo
           rar_prior_slot=p
           p=nextp(p)
        enddo
     enddo
  enddo
  stat(10,8)=count(r_expect>0)
  do l=8,13
     write(*,'(A,1X,A,12(1X,I0))')'RAR_G434_TREE_V1',trim(label),myid,l,stat(:,l)
  enddo
  deallocate(r_owner,r_expect)
end subroutine rar_tree_census
