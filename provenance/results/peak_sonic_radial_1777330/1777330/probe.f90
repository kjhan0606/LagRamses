! Frozen Cartesian patch, complete six-cell stencils, transport only.
program peak_sonic_flux
  use amr_parameters
  use hydro_parameters
  implicit none
  integer :: m,b,i,j,k,l,n,mode,it,x,y,z,q,idx
  integer :: pos(3,nvector)
  real(dp) :: dt,base,dx
  real(dp),allocatable :: a(:,:,:,:),du(:,:,:,:)
  real(dp),save :: u(nvector,-1:4,-1:4,-1:4,nvar),g(nvector,-1:4,-1:4,-1:4,3)
  real(dp),save :: flux(nvector,3,3,3,nvar,3),tmp(nvector,3,3,3,2,3),outer(nvector,2,0:3,0:3,nvar,3)
  open(11,file='patch.bin',access='stream',form='unformatted',status='old')
  read(11)n,dx,base
  if(mod(n,2)/=0.or.n<4.or.n>128.or.dx<=0.or.base<=0)error stop 'invalid patch'
  allocate(a(-1:n+2,-1:n+2,-1:n+2,5),du(n,n,n,5))
  read(11)a
  close(11)
  gamma=5d0/3d0;smallr=1d-10;smallc=1d-10;scheme='muscl';pressure_fix=.false.
  outer=0d0;g=0d0
  open(12,file='flux.bin',access='stream',form='unformatted',status='new')
  m=n/2
  do it=0,1
     dt=base/2**it
     do mode=1,4
        slope_type=1;riemann='llf'
        if(mode==2)slope_type=9
        if(mode==3)riemann='hllc'
        if(mode==4)slope_type=0
        do b=0,m**3-1,nvector
           q=min(nvector,m**3-b)
           u=0d0
           do l=1,q
              idx=b+l-1
              x=2*mod(idx,m);y=2*mod(idx/m,m);z=2*(idx/m**2)
              pos(:,l)=[x,y,z]
              u(l,:,:,:,1:5)=a(x-1:x+4,y-1:y+4,z-1:z+4,:)
           enddo
           call unsplit(u,g,flux,tmp,dx,dx,dx,dt,q,outer)
           do l=1,q
              x=pos(1,l);y=pos(2,l);z=pos(3,l)
              do k=1,2
                 do j=1,2
                    do i=1,2
                       du(x+i,y+j,z+k,:)=flux(l,i,j,k,1:5,1)-flux(l,i+1,j,k,1:5,1) &
                            +flux(l,i,j,k,1:5,2)-flux(l,i,j+1,k,1:5,2) &
                            +flux(l,i,j,k,1:5,3)-flux(l,i,j,k+1,1:5,3)
                    enddo
                 enddo
              enddo
           enddo
        enddo
        write(12)du
     enddo
  enddo
  close(12)
end program
