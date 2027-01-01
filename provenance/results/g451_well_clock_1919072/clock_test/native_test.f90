module amr_parameters
 implicit none
 integer,parameter :: dp=8,ndim=3,levelmin=8,nlevelmax=20,twotondim=8,amr_block_size=1
end module
module amr_commons
 implicit none
 integer :: myid=1,ncoarse=0,nstep_coarse=572,numbl(1,20)=1,headl(1,20)=1,next(1)=0,son(8)=0,nsubcycle(20)=1
 real(8) :: t=-21d0,aexp=.02d0,dtnew(20)=.25d0,xg(1,3)
end module
module hydro_commons
 implicit none
 real(8) :: uold(8,5)
end module
module poisson_commons
 implicit none
 real(8) :: f(8,3)=0d0,phi(8)
end module
program synthetic
 use amr_commons
 use hydro_commons
 use poisson_commons
 implicit none
 integer :: i
 xg(1,:)=(/10.5d0,30.5d0,50.5d0/)/2048.d0
 uold=0d0
 uold(:,1)=2.d0
 uold(:,5)=3.d0
 do i=1,8
   phi(i)=real(i,8)
 enddo
 call g451_well_clock(12,1)
 f(:,1)=4.d0
 uold(:,2)=1.d0
 uold(:,5)=3.25d0
 phi=phi-2.d0
 call g451_well_clock(12,2)
end program
