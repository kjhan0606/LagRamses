! Two frozen source epochs on a periodic octree. No RAMSES timestep or file I/O.
program test_qumond_fixed_epoch
  use amr_commons, only: dp,active,son,xg,ncpu,ncoarse,levelmin,nlevelmax,boxlen, &
       aexp,h0,boxlen_ini,omega_m,omega_l,cosmo,use_mond,a0_mond,g_ext_mond,units_time,units_length
  use qumond_composite, only: composite_mesh_t,composite_native_build,composite_slopes,composite_apply
  use qumond_composite_runtime, only: qumond_fixed_epoch_fields
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  integer :: base,epoch,status
  type(composite_mesh_t) :: mesh
  real(dp),parameter :: epochs(2)=[0.02d0,0.05d0]
  real(dp) :: errors(3,2),previous(3,2,2)

  ncpu=1;ncoarse=1;amr_block_size=8;boxlen=1d0
  omega_m=0.0493017d0;omega_l=1d0-omega_m;h0=67.36d0;boxlen_ini=25d0
  a0_mond=1.2d-8;g_ext_mond=[0d0,0.5d0*a0_mond,0d0]
  do base=3,4
     call populate_octree(base)
     call composite_native_build(mesh,status)
     if(status/=0)error stop 'native octree geometry'
     do epoch=1,size(epochs)
        call measure(mesh,epochs(epoch),errors)
        if(base==4)then
           if(any(errors>=previous(:,:,epoch)))error stop 'force errors did not decrease in each region'
        endif
        previous(:,:,epoch)=errors
     enddo
     do epoch=1,nlevelmax
        deallocate(active(epoch)%igrid)
     enddo
     deallocate(active,xg,son)
  enddo
  print '(a)','PASS fixed-epoch QUMOND interface regression'
contains
  subroutine populate_octree(level)
    integer,intent(in) :: level
    integer :: capacity,lev,g,grid,child,cell,d,next_grid
    real(dp) :: position(3)
    levelmin=level;nlevelmax=level+1
    capacity=(8**nlevelmax-1)/7
    allocate(active(nlevelmax),xg(capacity,3),son(1+8*(capacity+amr_block_size)))
    son=0;son(1)=1;xg(1,:)=0.5d0;next_grid=1
    do lev=1,nlevelmax
       allocate(active(lev)%igrid(8**(lev-1)))
       active(lev)%ngrid=0
    enddo
    active(1)%igrid(1)=1;active(1)%ngrid=1
    do lev=1,levelmin
       do g=1,active(lev)%ngrid
          grid=active(lev)%igrid(g)
          do child=1,8
             do d=1,3
                position(d)=xg(grid,d)+(ibits(child-1,d-1,1)-0.5d0)*0.5d0**lev
             enddo
             ! Faces normal and tangential to the wave, including periodic seams.
             if(lev==levelmin.and.(position(1)>=0.5d0.or.position(2)>=0.5d0))cycle
             next_grid=next_grid+1
             cell=ICELL_OF(grid,child)
             son(cell)=next_grid;xg(next_grid,:)=position
             active(lev+1)%ngrid=active(lev+1)%ngrid+1
             active(lev+1)%igrid(active(lev+1)%ngrid)=next_grid
          enddo
       enddo
    enddo
  end subroutine

  subroutine measure(m,scale_factor,errors)
    type(composite_mesh_t),intent(in) :: m
    real(dp),intent(in) :: scale_factor
    real(dp),intent(out) :: errors(3,2)
    real(dp) :: density(m%n),pn(m%n),pq(m%n),ph(m%n),gradient(3,m%n),lap(m%n)
    real(dp) :: reference_n(m%n),reference_q(m%n),reference_ph(m%n),isolated_p
    real(dp) :: exact(m%n,2),half_cell(m%n),angle(m%n),square_error(m%n)
    real(dp) :: wave,p_ref,a0_ref,p_used,a0_used,ext(3),residual(2),balance,source_error
    integer :: f,left,right,region(m%n),subset,field,iterations(2),ierr
    logical :: selected(m%n)
    real(dp),parameter :: amplitude=0.5d0,phase=0.37d0

    cosmo=.true.;use_mond=.true.;aexp=scale_factor
    wave=2d0*acos(-1d0)/m%box
    angle=wave*m%center(1,:)+phase
    half_cell=0.5d0*wave*m%width
    ! Exact cell averages of 1 - D cos(kx+phase); the total mass is one.
    density=1d0-amplitude*cos(angle)*sin(half_cell)/half_cell
    p_ref=1.5d0*omega_m*scale_factor
    ! Independent cgs conversion for the lagRamses cuRamses/units.f90 convention.
    a0_ref=a0_mond*3.08d24*scale_factor**3/(1d12*h0*boxlen_ini)
    exact(:,1)=p_ref*amplitude*sin(angle)/wave
    exact(:,2)=0.5d0*(1d0+sqrt(1d0+4d0/sqrt((exact(:,1)/a0_ref)**2+0.25d0)))*exact(:,1)
    pn=0d0;pq=0d0
    call qumond_fixed_epoch_fields(m,density,pn,pq,.false.,ph,p_used,a0_used,ext,iterations,residual,balance)
    if(abs(p_used/p_ref-1d0)>1d-12.or.abs(a0_used/a0_ref-1d0)>1d-12)error stop 'epoch coefficients'
    if(any(abs(ext/a0_ref-[0d0,0.5d0,0d0])>1d-12))error stop 'external field conversion'
    if(any(residual>1d-9).or.balance>1d-12)error stop 'solver residual or phantom mass'
    call composite_apply(m,pq-pn,lap,ierr)
    if(ierr/=0)error stop 'phantom potential Laplacian'
    source_error=sqrt(sum(m%volume*(lap/p_ref-ph)**2)/sum(m%volume*ph**2))
    if(.not.ieee_is_finite(source_error).or.source_error>2d-8)error stop 'phantom density units'

    region=3
    do f=1,m%nface
       left=m%left(f);right=m%right(f)
       if(m%level(left)==m%level(right))cycle
       region(left)=1+m%level(left)-levelmin
       region(right)=1+m%level(right)-levelmin
    enddo
    do field=1,2
       if(field==1)then
          call composite_slopes(m,pn,gradient,ierr)
       else
          call composite_slopes(m,pq,gradient,ierr)
       endif
       if(ierr/=0)error stop 'force at cell centre'
       gradient(1,:)=gradient(1,:)+exact(:,field)
       square_error=sum(gradient**2,dim=1)
       do subset=1,3
          selected=region==subset
          if(.not.any(selected))error stop 'empty interface or interior'
          errors(subset,field)=sqrt(sum(m%volume*square_error,mask=selected)/ &
               sum(m%volume*exact(:,field)**2,mask=selected))
       enddo
    enddo
    if(.not.all(ieee_is_finite(errors)))error stop 'non-finite force'
    if(levelmin==4.and.maxval(errors)>0.10d0)error stop 'resolved force error exceeds 10 percent'
    print '(a,2i7,f7.3,6es13.5,a,3es12.3)','level, leaves, a, N/Q coarse/fine/interior ', &
         levelmin,m%n,scale_factor,errors,'; residuals, source error ',residual,source_error

    ! Reusing converged potentials at the same epoch must preserve the solution.
    call qumond_fixed_epoch_fields(m,density,pn,pq,.true.,ph,p_used,a0_used,ext,iterations,residual,balance)
    if(any(iterations/=0))error stop 'fixed-epoch warm start'

    ! Rescale the density in the isolated box to reproduce both cosmological
    ! potentials. Phantom density carries the same inverse Poisson factor.
    reference_n=pn;reference_q=pq;reference_ph=ph
    cosmo=.false.
    isolated_p=4d0*acos(-1d0)
    units_time=scale_factor**2/(h0*1d5/3.08d24)
    units_length=scale_factor*boxlen_ini*3.08d24/(h0/100d0)
    density=density*(p_ref/isolated_p)
    pn=0d0;pq=0d0
    call qumond_fixed_epoch_fields(m,density,pn,pq,.false.,ph,p_used,a0_used,ext,iterations,residual,balance)
    if(p_used/=isolated_p.or.abs(a0_used/a0_ref-1d0)>1d-12)error stop 'isolated coefficients'
    if(maxval(abs(pn-reference_n))>1d-7*maxval(abs(reference_n)))error stop 'isolated Newtonian potential'
    if(maxval(abs(pq-reference_q))>1d-7*maxval(abs(reference_q)))error stop 'isolated QUMOND potential'
    if(maxval(abs(ph*isolated_p-reference_ph*p_ref))>1d-7*maxval(abs(reference_ph*p_ref))) &
         error stop 'isolated phantom source'
    use_mond=.false.
    call qumond_fixed_epoch_fields(m,density,pn,pq,.false.,ph,p_used,a0_used,ext,iterations,residual,balance)
    if(p_used/=4d0*acos(-1d0).or.any(pq/=pn).or.iterations(2)/=0.or.any(ph/=0d0)) &
         error stop 'isolated Newtonian control'
  end subroutine
end program
