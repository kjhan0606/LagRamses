! Separate positive-EH candidate. Unit periodic cube, G=1, double precision.
! Cubic FFTW C layout reduces the contiguous Fortran index.
subroutine bimond_rational_grid(n,a,b,a0,ordinary,d,iterations,relative,status)
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use iso_c_binding
  implicit none
  include "fftw3.f03"
  integer,intent(in)::n
  real(8),intent(in)::a(n,n,n),b(n,n,n),a0
  real(8),intent(out)::ordinary(n,n,n),d(n,n,n),relative
  integer,intent(out)::iterations,status
  type(c_ptr)::forward,inverse
  integer::i,j,k,line,alloc_status
  real(8),allocatable::rhs(:,:,:),res(:,:,:),trial(:,:,:),work(:,:,:),green(:,:,:)
  complex(8),allocatable::spectrum(:,:,:)
  real(8)::wave(n),fourpi,magnitude,slope,ratio,peak,lo,hi,step
  status=1
  iterations=0
  relative=huge(1d0)
  if(n<4.or.n>256.or.a0<=0.or..not.ieee_is_finite(a0))return
  if(.not.all(ieee_is_finite(a)).or..not.all(ieee_is_finite(b)).or.minval(a)<0.or.minval(b)<0)return
  allocate(rhs(n,n,n),res(n,n,n),trial(n,n,n),work(n,n,n),green(n/2+1,n,n),spectrum(n/2+1,n,n),stat=alloc_status)
  if(alloc_status/=0)return
  forward=fftw_plan_dft_r2c_3d(n,n,n,work,spectrum,FFTW_ESTIMATE)
  if(.not.c_associated(forward))return
  inverse=fftw_plan_dft_c2r_3d(n,n,n,spectrum,work,FFTW_ESTIMATE)
  if(.not.c_associated(inverse))then
     call fftw_destroy_plan(forward)
     return
  endif
  fourpi=4d0*acos(-1d0)
  do i=1,n
     wave(i)=-4d0*(n*sin(acos(-1d0)*(i-1)/n))**2
  enddo
  green=0
  do k=1,n
     do j=1,n
        do i=1,n/2+1
           if(i+j+k>3)green(i,j,k)=1d0/((wave(i)+wave(j)+wave(k))*n**3)
        enddo
     enddo
  enddo
  ! Sum potential and residual preconditioner use identical Green functions.
  work=fourpi*(a+b)
  call invert()
  ordinary=work
  rhs=a-b
  if(maxval(rhs)==minval(rhs))rhs=0
  rhs=fourpi*(rhs-sum(rhs)/n**3)
  magnitude=norm2(rhs)
  d=0
  res=rhs
  status=2
  if(magnitude==0.and.all(rhs==0))then
     relative=0
     status=0
  else if(magnitude>0.and.ieee_is_finite(magnitude))then
     do while(iterations<500)
        work=res
        call invert()
        slope=sum(work*res)
        if(.not.ieee_is_finite(slope).or.slope>=0)exit
        if(iterations==0)then
           peak=0
           do i=1,3
              peak=max(peak,n*maxval(abs(cshift(work,1,i)-work)))
           enddo
           if(peak<=0)exit
           step=0.5d0+sqrt(0.25d0+4*a0/peak)
        endif
        lo=0
        hi=0
        do line=1,64
           trial=d+step*work
           trial=trial-sum(trial)/n**3
           call residual()
           ratio=sum(work*res)/slope
           if(.not.ieee_is_finite(ratio))goto 900
           if(ratio>=0.and.ratio<=0.25d0)exit
           if(ratio<0)then
              hi=step
           else
              lo=step
           endif
           step=merge(2*lo,0.5d0*(lo+hi),hi==0)
        enddo
        if(line>64)exit
        d=trial
        iterations=iterations+1
        relative=norm2(res)/magnitude
        if(relative<=1d-9)then
           status=0
           exit
        endif
     enddo
  endif
900 continue
  call fftw_destroy_plan(forward)
  call fftw_destroy_plan(inverse)
  ordinary=0.5d0*(ordinary+d)
  if(.not.all(ieee_is_finite(ordinary)).or..not.all(ieee_is_finite(d)))status=3
contains
  subroutine invert()
    call fftw_execute_dft_r2c(forward,work,spectrum)
    spectrum=spectrum*green
    call fftw_execute_dft_c2r(inverse,spectrum,work)
  end subroutine invert

  subroutine residual()
    integer::ix,iy,iz,ii,jj,kk,sx,sy,sz
    real(8)::gx,gy,gz,mag,factor
    res=rhs
    ! Each oriented gradient contributes to the centre and three neighbours
    ! through its transpose. Signs cancel within each gradient/adjoint pair.
    do sz=-1,1,2
       do sy=-1,1,2
          do sx=-1,1,2
             do iz=1,n
                kk=1+modulo(iz-1+sz,n)
                do iy=1,n
                   jj=1+modulo(iy-1+sy,n)
                   do ix=1,n
                      ii=1+modulo(ix-1+sx,n)
                      gx=n*(trial(ii,iy,iz)-trial(ix,iy,iz))
                      gy=n*(trial(ix,jj,iz)-trial(ix,iy,iz))
                      gz=n*(trial(ix,iy,kk)-trial(ix,iy,iz))
                      mag=sqrt(gx*gx+gy*gy+gz*gz)
                      factor=n*mag/(8*(mag+4*a0))
                      res(ix,iy,iz)=res(ix,iy,iz)-factor*(gx+gy+gz)
                      res(ii,iy,iz)=res(ii,iy,iz)+factor*gx
                      res(ix,jj,iz)=res(ix,jj,iz)+factor*gy
                      res(ix,iy,kk)=res(ix,iy,kk)+factor*gz
                   enddo
                enddo
             enddo
          enddo
       enddo
    enddo
  end subroutine residual
end subroutine bimond_rational_grid
