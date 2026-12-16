! A synchronous two-level, single-rank composite wave step.
! The kinetic Hamiltonian is (hbar/2) M^(-1/2) B^T W B M^(-1/2).
! Each row of B is a difference across one fine-sized face segment.
subroutine fdm_composite_step(dt)
  use amr_commons
  use poisson_commons
  use fdm_commons
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  real(dp),intent(in)::dt
  integer::n,nfine,nleaf,nface,l,i,j,k,ind,grid,cell,corner(3),bits(3)
  integer::width,idx,direction,face,near(3),left,right,fine_id,coarse_id,sgn,axis,shift,pos(3)
  integer,allocatable::owner(:,:,:),slot(:),lattice(:,:),face_slot(:,:),face_width(:)
  logical,allocatable::fine(:),crosses(:)
  real(dp),allocatable::mass(:),inv_root(:),face_coef(:,:),weight(:)
  complex(dp),allocatable::q(:),constant(:),work(:)
  real(dp)::dx,h,coord_width,offset(3),coarse_scale,distance,phase
  real(dp)::coarse_sign,tangent,constant_error,total_before,total_after
  real(dp)::signed_flux,unsigned_flux,patch_error,residual,kick_error,affine_error,centre
  integer::drift

  if(.not.(ndim==3.and.ncpu==1.and.nlevelmax==levelmin+1.and.hbar_code>0.0d0))then
     if(myid==1)write(*,*)'ERROR: composite wave step requires a single-rank 3D two-level mesh'
     call clean_stop
  end if
  coarse_scale=dble(icoarse_max-icoarse_min+1)
  if(coarse_scale/=dble(jcoarse_max-jcoarse_min+1).or.coarse_scale/=dble(kcoarse_max-kcoarse_min+1))then
     write(*,*)'ERROR: composite wave step requires a cubic box'
     call clean_stop
  end if
  n=int(coarse_scale)*2**levelmin
  nfine=2*n
  dx=boxlen/dble(n)
  h=0.5d0*dx
  offset=[dble(icoarse_min),dble(jcoarse_min),dble(kcoarse_min)]
  nleaf=0
  do l=levelmin,nlevelmax
     do i=1,active(l)%ngrid
        grid=active(l)%igrid(i)
        do ind=1,twotondim
           cell=ICELL_OF(grid,ind)
           if(son(cell)==0)nleaf=nleaf+1
        end do
     end do
  end do
  allocate(owner(0:nfine-1,0:nfine-1,0:nfine-1),slot(nleaf),lattice(3,nleaf),fine(nleaf),mass(nleaf))
  owner=0
  idx=0
  do l=levelmin,nlevelmax
     width=2**(nlevelmax-l)
     coord_width=0.5d0**l
     do i=1,active(l)%ngrid
        grid=active(l)%igrid(i)
        do ind=1,twotondim
           cell=ICELL_OF(grid,ind)
           if(son(cell)/=0)cycle
           bits=[iand(ind-1,1),iand(ishft(ind-1,-1),1),iand(ishft(ind-1,-2),1)]
           pos=floor((xg(grid,1:3)-offset)/coord_width+dble(bits)-0.5d0)
           corner=width*pos
           if(any(corner<0).or.any(corner+width>nfine))then
              write(*,*)'ERROR: composite wave leaf lies outside the periodic box'
              call clean_stop
           end if
           if(any(owner(corner(1):corner(1)+width-1,corner(2):corner(2)+width-1, &
                corner(3):corner(3)+width-1)/=0))then
              write(*,*)'ERROR: overlapping composite wave leaves'
              call clean_stop
           end if
           idx=idx+1
           slot(idx)=cell
           lattice(:,idx)=pos
           fine(idx)=width==1
           mass(idx)=(h*dble(width))**3
           owner(corner(1):corner(1)+width-1,corner(2):corner(2)+width-1,corner(3):corner(3)+width-1)=idx
        end do
     end do
  end do
  if(any(owner==0).or..not.any(fine).or.all(fine))then
     write(*,*)'ERROR: incomplete or degenerate two-level wave mesh'
     call clean_stop
  end if

  nface=0
  do direction=1,3
     nface=nface+count(owner/=cshift(owner,1,direction))
  end do
  allocate(face_slot(6,nface),face_width(nface),face_coef(6,nface),weight(nface),crosses(nface),inv_root(nleaf))
  inv_root=1.0d0/sqrt(mass)
  face=0
  do direction=1,3
     do k=0,nfine-1
        do j=0,nfine-1
           do i=0,nfine-1
              near=[i,j,k]
              near(direction)=modulo(near(direction)+1,nfine)
              left=owner(i,j,k)
              right=owner(near(1),near(2),near(3))
              if(left==right)cycle
              face=face+1
              crosses(face)=fine(left).neqv.fine(right)
              face_width(face)=2
              face_slot(1:2,face)=[left,right]
              face_coef(1:2,face)=[-inv_root(left),inv_root(right)]
              distance=h
              if(.not.fine(left))distance=distance+0.5d0*h
              if(.not.fine(right))distance=distance+0.5d0*h
              weight(face)=0.5d0*hbar_code*h*h/distance
              if(.not.crosses(face))cycle

              ! Linear interpolation transverse to the normal, followed by
              ! the adjoint distribution in the Hamiltonian application.
              if(fine(left))then
                 fine_id=left
                 coarse_id=right
                 coarse_sign=1.0d0
              else
                 fine_id=right
                 coarse_id=left
                 coarse_sign=-1.0d0
              end if
              sgn=2
              do axis=1,3
                 if(axis==direction)cycle
                 tangent=(dble(lattice(axis,fine_id))-2.0d0*dble(lattice(axis,coarse_id))-0.5d0)*0.25d0
                 if(abs(tangent)/=0.125d0)then
                    write(*,*)'ERROR: inconsistent transverse composite face geometry'
                    call clean_stop
                 end if
                 do shift=-1,1,2
                    pos=lattice(:,coarse_id)
                    pos(axis)=modulo(pos(axis)+shift,n)
                    idx=owner(2*pos(1),2*pos(2),2*pos(3))
                    if(fine(idx))then
                       write(*,*)'ERROR: composite wave requires complete coarse transverse stencils'
                       call clean_stop
                    end if
                    sgn=sgn+1
                    face_slot(sgn,face)=idx
                    face_coef(sgn,face)=coarse_sign*tangent*dble(shift)*inv_root(idx)
                 end do
              end do
              face_width(face)=sgn
           end do
        end do
     end do
  end do
  if(face/=nface.or..not.any(crosses))then
     write(*,*)'ERROR: incomplete composite wave face graph'
     call clean_stop
  end if

  allocate(q(nleaf),constant(nleaf),work(nleaf))
  constant=cmplx(sqrt(mass),0.0d0,dp)
  call apply_hamiltonian(constant,work)
  constant_error=maxval(abs(work))
  if(.not.(ieee_is_finite(constant_error).and.constant_error<=1.0d-11))then
     write(*,*)'ERROR: composite wave Hamiltonian does not annihilate a constant state'
     call clean_stop
  end if
  ! In the supported aligned geometry a locally affine field has
  ! constant normal flux, hence a vanishing leaf divergence away
  ! from the periodic seam where the manufactured field jumps.
  affine_error=0.0d0
  do direction=1,3
     do i=1,nleaf
        centre=(dble(lattice(direction,i))+0.5d0)*merge(h,dx,fine(i))
        constant(i)=cmplx(centre*sqrt(mass(i)),0.0d0,dp)
     end do
     call apply_hamiltonian(constant,work)
     do i=1,nleaf
        if(any(dble(lattice(:,i))+0.5d0<merge(4.0d0,2.0d0,fine(i))))cycle
        if(any(dble(lattice(:,i))+0.5d0>merge(dble(nfine)-4.0d0,dble(n)-2.0d0,fine(i))))cycle
        affine_error=max(affine_error,abs(work(i))*inv_root(i))
     end do
  end do
  if(.not.(affine_error<=1.0d-8*hbar_code/(dx*dx)))then
     write(*,*)'ERROR: composite wave interface failed the local affine consistency check',affine_error
     call clean_stop
  end if
  q=cmplx(psi_re(slot),psi_im(slot),dp)*sqrt(mass)
  total_before=sum(abs(q)**2)
  do drift=1,2
     call advance_cn(0.5d0*dt,signed_flux,unsigned_flux,patch_error,residual)
     write(*,'(A,1X,3(I0,1X),6(ES25.16E3,1X))') 'RAR_FDM_COMPOSITE_DRIFT_V1', &
          nstep_coarse,drift,count(crosses),0.5d0*dt,signed_flux,unsigned_flux,patch_error,residual,constant_error
     if(drift==1)then
        kick_error=0.0d0
        do i=1,nleaf
           phase=phi(slot(i))*dt/hbar_code
           work(i)=q(i)*cmplx(cos(phase),-sin(phase),dp)
           kick_error=max(kick_error,abs(abs(work(i))**2-abs(q(i))**2))
        end do
        q=work
        if(.not.(kick_error<=1.0d-13*total_before))then
           write(*,*)'ERROR: composite wave potential kick changed a leaf norm'
           call clean_stop
        end if
     end if
  end do
  total_after=sum(abs(q)**2)
  if(.not.(abs(total_after-total_before)<=1.0d-10*total_before))then
     write(*,*)'ERROR: composite wave evolution failed the leaf norm check'
     call clean_stop
  end if
  psi_re(slot)=real(q,dp)*inv_root
  psi_im(slot)=aimag(q)*inv_root
  write(*,'(A,1X,3(I0,1X),5(ES25.16E3,1X))') 'RAR_FDM_COMPOSITE_STEP_V1', &
       nstep_coarse,nleaf,count(fine),dt,total_before,total_after,kick_error,affine_error

contains

  subroutine apply_hamiltonian(state,result)
    complex(dp),intent(in)::state(:)
    complex(dp),intent(out)::result(:)
    complex(dp)::jump
    integer::f,s,entry

    result=cmplx(0.0d0,0.0d0,dp)
    do f=1,nface
       jump=cmplx(0.0d0,0.0d0,dp)
       do s=1,face_width(f)
          jump=jump+face_coef(s,f)*state(face_slot(s,f))
       end do
       jump=weight(f)*jump
       do s=1,face_width(f)
          entry=face_slot(s,f)
          result(entry)=result(entry)+face_coef(s,f)*jump
       end do
    end do
  end subroutine apply_hamiltonian

  subroutine advance_cn(interval,flux,flux_l1,balance,error)
    real(dp),intent(in)::interval
    real(dp),intent(out)::flux,flux_l1,balance,error
    complex(dp),allocatable::b(:),x(:),r(:),r0(:),p(:),v(:),s(:),w(:)
    complex(dp)::gamma,gamma_old,alpha,omega,beta,jump,patch_jump,shift_cn,denom
    real(dp)::tol,bnorm,ds,patch_mass_before,patch_mass_after
    integer::iter,f,jface,leaf

    allocate(b(nleaf),x(nleaf),r(nleaf),r0(nleaf),p(nleaf),v(nleaf),s(nleaf),w(nleaf))
    shift_cn=cmplx(0.0d0,0.5d0*interval,dp)
    call apply_hamiltonian(q,w)
    b=q-shift_cn*w
    x=q
    r=-2.0d0*shift_cn*w
    r0=r
    p=0.0d0
    v=0.0d0
    gamma_old=1.0d0
    alpha=1.0d0
    omega=1.0d0
    bnorm=sqrt(sum(abs(b)**2))
    tol=fdm_cn_tol*bnorm
    do iter=1,300
       if(sqrt(sum(abs(r)**2))<=tol)exit
       gamma=dot_product(r0,r)
       if(abs(gamma)<=tiny(1.0d0).or.abs(omega)<=tiny(1.0d0))exit
       beta=(gamma/gamma_old)*(alpha/omega)
       p=r+beta*(p-omega*v)
       call apply_hamiltonian(p,w)
       v=p+shift_cn*w
       denom=dot_product(r0,v)
       if(abs(denom)<=tiny(1.0d0))exit
       alpha=gamma/denom
       s=r-alpha*v
       x=x+alpha*p
       if(sqrt(sum(abs(s)**2))<=tol)exit
       call apply_hamiltonian(s,w)
       w=s+shift_cn*w
       denom=dot_product(w,w)
       if(abs(denom)<=tiny(1.0d0))exit
       omega=dot_product(w,s)/denom
       x=x+omega*s
       r=s-omega*w
       gamma_old=gamma
    end do
    call apply_hamiltonian(x,w)
    error=sqrt(sum(abs(b-x-shift_cn*w)**2))/bnorm
    if(.not.(ieee_is_finite(error).and.error<=max(10.0d0*fdm_cn_tol,1.0d-13)))then
       write(*,*)'ERROR: composite wave CN residual exceeds tolerance',error
       call clean_stop
    end if

    ! Use the CN midpoint for both sides of the discrete continuity equation.
    s=0.5d0*(q+x)
    flux=0.0d0
    flux_l1=0.0d0
    do f=1,nface
       if(.not.crosses(f))cycle
       jump=0.0d0
       patch_jump=0.0d0
       do jface=1,face_width(f)
          leaf=face_slot(jface,f)
          jump=jump+face_coef(jface,f)*s(leaf)
          if(fine(leaf))patch_jump=patch_jump+face_coef(jface,f)*s(leaf)
       end do
       ds=2.0d0*interval*weight(f)*aimag(conjg(patch_jump)*jump)
       flux=flux+ds
       flux_l1=flux_l1+abs(ds)
    end do
    patch_mass_before=sum(abs(q)**2,mask=fine)
    patch_mass_after=sum(abs(x)**2,mask=fine)
    balance=patch_mass_after-patch_mass_before-flux
    if(.not.(abs(balance)<=1.0d-11*total_before))then
       write(*,*)'ERROR: composite wave boundary flux does not close the fine mass change',balance
       call clean_stop
    end if
    q=x
  end subroutine advance_cn

end subroutine fdm_composite_step
