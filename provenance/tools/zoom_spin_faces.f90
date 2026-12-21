! Offline evaluation of face fluxes at frozen gas states. No evolution or MPI.
program zoom_spin_faces
  use amr_parameters
  use hydro_parameters
  use amr_commons, only: myid,nstep_coarse,active
  implicit none
  integer :: ng,ns,b,l,i,j,k,t,h,lane,ii,jj,kk
  integer,allocatable :: lookup(:,:,:,:)
  real(dp),allocatable :: samples(:,:),du(:,:,:)
  real(dp) :: dt,dx
  real(dp),save :: u(nvector,-1:4,-1:4,-1:4,nvar),g(nvector,-1:4,-1:4,-1:4,3)
  real(dp),save :: flux(nvector,3,3,3,nvar,3),tmp(nvector,3,3,3,2,3),outer(nvector,2,0:3,0:3,nvar,3)
  if(nvar/=18.or.nvector/=32.or.ndim/=3)error stop 'wrong ABI'
  myid=1
  nstep_coarse=621
  levelmin=8
  nlevelmax=9
  scheme='muscl'
  riemann='hllc'
  slope_type=1
  pressure_fix=.false.
  gamma=5.d0/3
  smallc=1.d-10
  smallr=1.d-10
  dx=1.d0/256
  outer=0
  allocate(active(9))
  open(11,file='states.bin',access='stream',form='unformatted',status='old')
  read(11)ng,ns
  if(ng<=0.or.ng>256**3/8.or.ns<=0.or.ns>256**3)error stop 'shape'
  allocate(lookup(-1:4,-1:4,-1:4,ng),samples(21,ns),du(4,8,ng))
  read(11)lookup,samples
  close(11)
  if(minval(lookup)<1.or.maxval(lookup)>ns)error stop 'bad index'
  active(8)%ngrid=ng
  open(12,file='changes.bin',access='stream',form='unformatted',status='new')
  do t=0,1
     dt=0.0425d0/2**t
     do b=1,ng,nvector
        lane=min(nvector,ng-b+1)
        u=0
        g=0
        do l=1,lane
           do k=-1,4
              do j=-1,4
                 do i=-1,4
                    h=lookup(i,j,k,b+l-1)
                    u(l,i,j,k,:)=samples(1:18,h)
                    g(l,i,j,k,:)=samples(19:21,h)
                 enddo
              enddo
           enddo
        enddo
        call peak_unsplit(u,g,flux,tmp,dx,dx,dx,dt,lane,outer)
        do l=1,lane
           do h=0,7
              ii=1+ibits(h,0,1)
              jj=1+ibits(h,1,1)
              kk=1+ibits(h,2,1)
              du(:,h+1,b+l-1)=flux(l,ii,jj,kk,1:4,1)-flux(l,ii+1,jj,kk,1:4,1) &
                   +flux(l,ii,jj,kk,1:4,2)-flux(l,ii,jj+1,kk,1:4,2) &
                   +flux(l,ii,jj,kk,1:4,3)-flux(l,ii,jj,kk+1,1:4,3)
           enddo
        enddo
     enddo
     write(12)du
  enddo
  close(12)
end program
