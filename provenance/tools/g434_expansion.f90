! Short diagnostic only. Sample the transport input, before set_uold
! overwrites it. Keep the union for eight steps to avoid flag chatter.
module expansion_mask
  use amr_commons
  use hydro_commons
#include "amr_index.h"
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer,parameter::capacity=128
  integer::ncenter=0,centers(3,capacity),sample_step=-1
contains
  subroutine expansion_score(g,k,valid,score)
    integer,intent(in)::g,k
    logical,intent(out)::valid
    real(dp),intent(out)::score
    integer::i,d,bit,sibling,inner,outer,parent,other
    real(dp)::rho,heat,v,sgn,dl,dr
    valid=.false.;score=0
    i=ICELL_OF(g,k)
    if(son(i)/=0)return
    rho=uold(i,1)
    if(.not.ieee_is_finite(rho).or.rho<=0)error stop 151
    heat=uold(i,5)-.5d0*sum(uold(i,2:4)**2)/rho
    if(.not.ieee_is_finite(heat).or.heat<=0)error stop 152
    do d=1,3
       bit=ibits(k-1,d-1,1)
       sibling=ieor(k-1,2**(d-1))+1
       inner=ICELL_OF(g,sibling)
       parent=nbor(g,2*d-1+bit)
       if(parent<=0)return
       other=son(parent)
       if(other<=0)return
       outer=ICELL_OF(other,sibling)
       if(son(outer)/=0.or.son(inner)/=0)return
       if(min(uold(outer,1),uold(inner,1))<=0)error stop 153
       v=uold(i,d+1)/rho
       sgn=2*bit-1
       dl=sgn*(v-uold(inner,d+1)/uold(inner,1))
       dr=sgn*(uold(outer,d+1)/uold(outer,1)-v)
       if(.not.all(ieee_is_finite([dl,dr])))error stop 154
       score=score+max(0.d0,min(dl,dr))**2
    enddo
    score=score*rho/(24*heat)
    if(.not.ieee_is_finite(score))error stop 155
    valid=.true.
  end subroutine

  subroutine sample_expansion()
    use mpi, only: MPI_Allgather,MPI_COMM_WORLD,MPI_INTEGER,MPI_SUCCESS
    integer::j,g,k,d,xyz(3),packet(1+3*capacity),allpack(1+3*capacity,ncpu),err,r,ntest,offset
    logical::valid
    real(dp)::score
    if(sample_step>=nstep_coarse.or.ncpu/=16)error stop 156
    sample_step=nstep_coarse
    packet=0;ntest=0
    do j=1,active(12)%ngrid
       g=active(12)%igrid(j)
       do k=1,8
          call expansion_score(g,k,valid,score)
          if(.not.valid)cycle
          ntest=ntest+1
          if(score<=1.d0)cycle
          do d=1,3
             xyz(d)=nint(xg(g,d)*4096)+ibits(k-1,d-1,1)-1
          enddo
          if(packet(1)>=capacity)error stop 157
          offset=1+3*packet(1)
          packet(offset+1:offset+3)=xyz
          packet(1)=packet(1)+1
          write(*,'(A,5(1x,I0),1x,ES25.16E3)')'G434_CENTER_V1',sample_step,myid,xyz,score
       enddo
    enddo
    call MPI_Allgather(packet,size(packet),MPI_INTEGER,allpack,size(packet),MPI_INTEGER,MPI_COMM_WORLD,err)
    if(err/=MPI_SUCCESS)error stop 158
    do r=1,ncpu
       do k=1,allpack(1,r)
          xyz=allpack(3*k-1:3*k+1,r)
          ! A selected centre should be covered by children on the next step.
          if(any(all(centers(:,:ncenter)==spread(xyz,2,ncenter),dim=1)))error stop 159
          if(ncenter>=capacity)error stop 160
          ncenter=ncenter+1
          centers(:,ncenter)=xyz
       enddo
    enddo
    write(*,'(A,5(1x,I0))')'G434_SAMPLE_V1',sample_step,myid,ntest,packet(1),ncenter
  end subroutine
end module

subroutine collect_expansion()
  use expansion_mask,only:sample_expansion
  implicit none
  call sample_expansion()
end subroutine
