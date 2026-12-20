! Two frozen source epochs on a periodic octree. No RAMSES timestep or file I/O.
program test_qumond_fixed_epoch
  use amr_commons, only: numbtot,dp,active,son,xg,ncpu,ncoarse,levelmin,nlevelmax,boxlen, &
       aexp,h0,boxlen_ini,omega_m,omega_b,omega_l,cosmo,use_mond,a0_mond,g_ext_mond,units_time,units_length, &
       t,nstep_coarse,mond_type,hydro,static,nsubcycle,nremap,use_fftw,filetype,sp
  use qumond_composite, only: composite_mesh_t,composite_native_build,composite_slopes,composite_apply,composite_solve
  use qumond_composite_runtime, only: qumond_fixed_epoch_fields,qumond_publish_fixed_source,qumond_restore_published
  use qumond_composite_runtime, only: qumond_guess_difference
  use poisson_commons, only: phi,phi_old,rho,f,qh_publish,qh_current,qh_previous, &
       qh_valid,qh_epoch,qh_time,qh_old_time,qumond_history_enter,qumond_history_configure
  use hydro_commons, only: uold,smallr
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  integer :: base,epoch,status,publication_base
  character(len=16) :: option,split_flag
  logical :: split_enabled
  type(composite_mesh_t) :: mesh
  real(dp),parameter :: epochs(2)=[0.02d0,0.05d0]
  real(dp) :: errors(3,2),previous(3,2,2)

  call check_guess()
  ncpu=1;ncoarse=1;amr_block_size=8;boxlen=1d0
  omega_m=0.0493017d0;omega_l=1d0-omega_m;h0=67.36d0;boxlen_ini=25d0
  a0_mond=1.2d-8;g_ext_mond=[0d0,0.5d0*a0_mond,0d0]
  split_flag=''
  call get_environment_variable('RAR_TEST_FORCE_SPLIT',split_flag)
  split_enabled=split_flag=='1'
  publication_base=3
  if(command_argument_count()>0)then
     call get_command_argument(1,option)
     if(command_argument_count()/=1)error stop 'expected one base resolution'
     select case(option)
     case('4')
        publication_base=4
     case('5')
        publication_base=5
     case default
        error stop 'optional base level must be 4 or 5'
     end select
  endif
#if defined(USE_FFTW) && (NPRE == 8)
  call populate_octree(3,1,.false.,.true.)
  call composite_native_build(mesh,status)
  if(status/=0.or.mesh%n/=512)error stop 'uniform preconditioner fixture'
  call check_preconditioner(mesh,.true.)
  call release_octree()
#endif
  do base=3,4
     call populate_octree(base,1,.false.)
     call composite_native_build(mesh,status)
     if(status/=0)error stop 'native octree geometry'
     call check_cloud_parents(mesh)
#if defined(USE_FFTW) && (NPRE == 8)
     call check_preconditioner(mesh,.false.)
#endif
     do epoch=1,size(epochs)
        call measure(mesh,epochs(epoch),errors)
        if(base==4)then
           if(any(errors>=previous(:,:,epoch)))error stop 'force errors did not decrease in each region'
        endif
        previous(:,:,epoch)=errors
     enddo
     call release_octree()
  enddo
  call populate_octree(3,2,.true.)
  call composite_native_build(mesh,status)
  if(status/=2)error stop 'a direct 4:1 face must fail the level-balance check'
  call release_octree()
  if(split_enabled)then
     do base=publication_base,publication_base+2
        ! Native composite builder needs a finer level slot, left empty here.
        call populate_octree(base,1,.false.,.true.)
        call composite_native_build(mesh,status)
        if(status/=0.or.mesh%n/=8**base)error stop 'uniform control geometry'
        call uniform_control(mesh)
        call release_octree()
     enddo
  endif
  call qumond_history_configure()
  if(qh_publish)then
     call populate_octree(publication_base,2,.false.)
     call composite_native_build(mesh,status)
     if(status/=0)error stop 'three-level native geometry'
     if(any([size(mesh%left),size(mesh%right),size(mesh%axis),size(mesh%area),size(mesh%distance)]/=mesh%nface)) &
          error stop 'face arrays must match the assembled subface count'
#if defined(USE_FFTW) && (NPRE == 8)
     call check_preconditioner(mesh,.false.)
#endif
     call check_publication(mesh)
     print '(a)','PASS three-level frozen publication'
  else if(command_argument_count()>0)then
     error stop 'the publication resolution argument requires composite publication'
  endif
  print '(a)','PASS fixed-epoch QUMOND interface regression'
contains
  subroutine check_guess()
    real(dp) :: guess(2),delta(2),finish,interval
    logical :: used
    ! Values of t**2 and -2*t**2 + 4 at consecutive integer times.
    finish=0d0;interval=0d0
    guess=[2d0,0d0]
    call qumond_guess_difference(guess,[1d0,2d0],[0d0,4d0],delta,finish,interval,2d0,1d0,0d0,used)
    if(used.or.any(guess/=[2d0,0d0]))error stop 'quadratic startup'
    guess=[7d0,-10d0]
    call qumond_guess_difference(guess,[4d0,-4d0],[1d0,2d0],delta,finish,interval,3d0,2d0,1d0,used)
    if(.not.used.or.any(guess/=[9d0,-14d0]))error stop 'quadratic extrapolation'
    guess=[19d0,-34d0]
    call qumond_guess_difference(guess,[9d0,-14d0],[4d0,-4d0],delta,finish,interval,5d0,3d0,2d0,used)
    if(used.or.any(guess/=[19d0,-34d0]))error stop 'variable-step fallback'
    call qumond_guess_difference(guess,[25d0,-46d0],[16d0,-28d0],delta,finish,interval,6d0,5d0,4d0,used)
    if(used.or.any(guess/=[19d0,-34d0]))error stop 'discontinuous history'
    print '(a)','PASS quadratic initial guess and secant fallback'
  end subroutine check_guess

  subroutine check_cloud_parents(m)
    use amr_commons, only: flag1,flag2
    use qumond_composite_clouds, only: distributed_cloud_map_t,mark_cloud_children,protect_cloud_parents
    type(composite_mesh_t),intent(in) :: m
    type(distributed_cloud_map_t) :: unused
    integer,allocatable :: hits(:)
    integer :: child(2),parent(2),j,added
    real(dp) :: h
    logical :: started
    allocate(flag1(size(son)),flag2(size(son)))
    flag1=0;flag2=1;started=.false.
    h=0.5d0**nlevelmax
    do j=1,2
       child(j)=active(nlevelmax)%igrid(j)
       parent(j)=findloc(son,child(j),dim=1)
       if(parent(j)<1)error stop 'missing test parent'
       hits=[findloc(m%cell,ICELL_OF(child(j),8),dim=1)]
       if(hits(1)<1)error stop 'missing test child'
       if(j==1)then
          call mark_cloud_children(m,nlevelmax,2*h,.false.,unused,hits,started)
          if(started)error stop 'broad cloud must allow coarsening'
       endif
       hits=[hits,hits]
       call mark_cloud_children(m,nlevelmax,h,.false.,unused,hits,started)
    enddo
    call protect_cloud_parents(levelmin,.false.,added)
    if(added/=2.or.any(flag1(parent)/=1).or.sum(flag1)/=2)error stop 'cloud union'
    flag1=0;started=.false.
    call mark_cloud_children(m,nlevelmax,h,.false.,unused,hits,started)
    call protect_cloud_parents(levelmin,.false.,added)
    if(added/=1.or.flag1(parent(2))/=1.or.sum(flag1)/=1)error stop 'stale cloud'
    call protect_cloud_parents(levelmin,.false.,added)
    if(added/=0)error stop 'duplicate cloud parent'
    deallocate(flag1,flag2)
    print *, 'PASS cloud parent protection',levelmin
  end subroutine
#if defined(USE_FFTW) && (NPRE == 8)
  subroutine check_preconditioner(m,uniform)
    type(composite_mesh_t),intent(in)::m
    logical,intent(in)::uniform
    real(dp)::p(m%n),rhs(m%n),x(m%n),ref(m%n),w(m%n),grad(3,m%n),other(3,m%n)
    real(dp)::k,res,diff,rel
    integer::it,baseline,err
    k=2d0*acos(-1d0)/m%box
    p=sin(k*(m%center(1,:)+2*m%center(3,:)))+0.25d0*cos(3*k*m%center(2,:))
    p=p-sum(m%volume*p)/sum(m%volume)
    call composite_apply(m,p,rhs,err)
    if(err/=0)error stop 'manufactured right hand side'
    ref=0d0
    call composite_solve(m,rhs,ref,1d-10,1200,40,baseline,res,err)
    if(err/=0.or.res>1d-10)error stop 'Jacobi reference'
    x=0d0
    call composite_solve(m,rhs,x,1d-10,1200,40,it,res,err,.true.)
    if(err/=0.or.res>1d-10)error stop 'FFT preconditioner solve'
    if(uniform.and.it/=1)error stop 'FFT must invert the uniform periodic operator in one step'
    call composite_apply(m,x,w,err)
    if(err/=0)error stop 'independent residual'
    rel=sqrt(sum(m%volume*(w-rhs)**2)/sum(m%volume*rhs**2))
    if(.not.ieee_is_finite(rel).or.rel>1.01d-10)error stop 'unpreconditioned residual'
    if(abs(sum(x*m%volume))>1d-12*sum(m%volume))error stop 'constant mode'
    if(maxval(abs(x-p))>1d-7)error stop 'manufactured solution'
    call composite_slopes(m,x,grad,err)
    if(err/=0)error stop 'FFT gradient'
    call composite_slopes(m,ref,other,err)
    if(err/=0)error stop 'Jacobi gradient'
    diff=maxval(abs(grad-other))/maxval(abs(other))
    if(.not.ieee_is_finite(diff).or.diff>1d-7)error stop 'force comparison'
    print '(a,3i9,2es17.8)','BASE_FFT_COMPARE leaves, Jacobi, FFT, residual, relative force ',m%n,baseline,it,rel,diff
    x=0d0
    call composite_solve(m,rhs+1d0,x,1d-9,100,10,it,res,err,.true.)
    if(err/=4.or.it/=0)error stop 'FFT cannot hide incompatible periodic source'
    call composite_solve(m,0d0*rhs,x,1d-9,100,10,it,res,err,.true.)
    if(err/=0.or.it/=0.or.any(x/=0d0))error stop 'FFT zero source'
    if(.not.uniform)then
       call composite_solve(m,rhs,x,1d-12,1,1,it,res,err,.true.)
       if(err/=2.or.it/=1)error stop 'premature FFT convergence'
    endif
  end subroutine
#endif

  subroutine release_octree()
    integer :: lev
    do lev=1,nlevelmax
       deallocate(active(lev)%igrid)
    enddo
    deallocate(active,xg,son,numbtot)
  end subroutine

  subroutine populate_octree(level,extra_levels,unbalanced,uniform)
    integer,intent(in) :: level,extra_levels
    logical,intent(in) :: unbalanced
    logical,optional,intent(in) :: uniform
    integer :: capacity,lev,g,grid,child,cell,d,next_grid
    real(dp) :: position(3)
    levelmin=level;nlevelmax=level+extra_levels
    capacity=(8**nlevelmax-1)/7
    allocate(numbtot(10,nlevelmax));numbtot=0
    allocate(active(nlevelmax),xg(capacity,3),son(1+8*(capacity+amr_block_size)))
    son=0;son(1)=1;xg(1,:)=0.5d0;next_grid=1
    do lev=1,nlevelmax
       allocate(active(lev)%igrid(8**(lev-1)))
       active(lev)%ngrid=0
    enddo
    active(1)%igrid(1)=1;active(1)%ngrid=1
    do lev=1,nlevelmax-1
       if(present(uniform))then
          if(uniform.and.lev==levelmin)exit
       endif
       do g=1,active(lev)%ngrid
          grid=active(lev)%igrid(g)
          do child=1,8
             do d=1,3
                position(d)=xg(grid,d)+(ibits(child-1,d-1,1)-0.5d0)*0.5d0**lev
             enddo
             ! Faces normal and tangential to the wave, including periodic seams.
             if(lev==levelmin.and.(position(1)>=0.5d0.or.position(2)>=0.5d0))cycle
             if(lev>levelmin)then
                if(any(position(1:2)<0.125d0).or.position(2)>=0.375d0)cycle
                if(.not.unbalanced.and.position(1)>=0.375d0)cycle
             endif
             next_grid=next_grid+1
             cell=ICELL_OF(grid,child)
             son(cell)=next_grid;xg(next_grid,:)=position
             active(lev+1)%ngrid=active(lev+1)%ngrid+1
             active(lev+1)%igrid(active(lev+1)%ngrid)=next_grid
          enddo
       enddo
    enddo
    numbtot(1,:)=active%ngrid
  end subroutine

  elemental real(dp) function compact_force(x) result(value)
    real(dp),intent(in) :: x
    real(dp),parameter :: half_width=0.25d0
    real(dp) :: u,pi
    pi=acos(-1d0)
    u=(modulo(x-0.375d0+0.5d0,1d0)-0.5d0)/half_width
    value=0d0
    if(abs(u)<1d0)value=0.4d0*half_width/(2d0*pi)*sin(pi*u)*(1d0+cos(pi*u))
  end function

  ! In this planar fixture the Newtonian field at a face follows from
  ! the exact cell-integrated density. Odd symmetry fixes the periodic
  ! constant for both fluxes. On a uniform grid the centre slope averages
  ! the two face forces. Verify this identity with actual uniform solves.
  elemental real(dp) function face_q(x,p,a0) result(q)
    real(dp),intent(in) :: x,p,a0
    real(dp) :: gn
    gn=p*compact_force(x)
    q=0.5d0*(1d0+sqrt(1d0+4d0/sqrt((gn/a0)**2+0.25d0)))*gn
  end function

  subroutine uniform_control(m)
    type(composite_mesh_t),intent(in) :: m
    real(dp) :: density(m%n),pn(m%n),pq(m%n),ph(m%n),grad(3,m%n),expected(m%n)
    real(dp) :: p,a0,external(3),res(2),balance,err
    integer :: it(2),step,ierr
    cosmo=.true.;use_mond=.true.
    density=1d0-(compact_force(m%center(1,:)+0.5d0*m%width)- &
         compact_force(m%center(1,:)-0.5d0*m%width))/m%width
    do step=1,size(epochs)
       aexp=epochs(step);pn=0d0;pq=0d0
       call qumond_fixed_epoch_fields(m,density,pn,pq,.false.,ph,p,a0,external,it,res,balance)
       if(any(res>1d-9).or.balance>1d-12)error stop 'uniform solve residual'
       if(any(abs(external/a0-[0d0,0.5d0,0d0])>1d-12))error stop 'transverse field'
       call composite_slopes(m,pq,grad,ierr)
       if(ierr/=0)error stop 'uniform control slopes'
       expected=0.5d0*(face_q(m%center(1,:)-0.5d0*m%width,p,a0)+face_q(m%center(1,:)+0.5d0*m%width,p,a0))
       grad(1,:)=grad(1,:)+expected
       err=sqrt(sum(grad**2)/sum(expected**2))
       if(.not.ieee_is_finite(err).or.err>1d-7)error stop 'uniform face average'
       print '(a,i4,f7.3,es19.10)','UNIFORM_CHECK ',levelmin,aexp,err
    enddo
  end subroutine

  subroutine split_error(m,acc,exact,p,a0,interface)
    type(composite_mesh_t),intent(in) :: m
    real(dp),intent(in) :: acc(m%n,3),exact(m%n),p,a0
    logical,intent(in) :: interface(m%n,2)
    real(dp) :: uniform(m%n),bias(m%n),extra(m%n),transverse(m%n)
    real(dp) :: total,base2,amr2,cross,side2,norm
    integer :: layer(m%n),old(m%n),i,j,k,l,r
    logical :: selected(m%n)
    uniform=0.5d0*(face_q(m%center(1,:)-0.5d0*m%width,p,a0)+face_q(m%center(1,:)+0.5d0*m%width,p,a0))
    bias=uniform-exact
    extra=acc(:,1)-uniform
    transverse=acc(:,2)**2+acc(:,3)**2
    ! Minimum face hops to either interface. Bin 3 includes all larger distances.
    layer=3
    where(any(interface,dim=2))layer=0
    do j=1,2
       old=layer
       do i=1,m%nface
          l=m%left(i);r=m%right(i)
          layer(l)=min(layer(l),old(r)+1)
          layer(r)=min(layer(r),old(l)+1)
       enddo
    enddo
    do k=1,9
       if(k<=2)then
          selected=interface(:,k)
       else if(k<=6)then
          selected=layer==k-3
       else
          selected=layer>=3.and.m%level==levelmin+k-7
       endif
       if(.not.any(selected))cycle
       norm=sum(m%volume*exact**2,mask=selected)
       if(norm<=0d0)then
          if(k<=6)error stop 'empty reference norm'
          ! Some interior levels lie wholly outside the compact support.
          ! Report leakage relative to the box RMS, never a local ratio.
          norm=sum(m%volume*exact**2)*sum(m%volume,mask=selected)/sum(m%volume)
          total=sum(m%volume*(acc(:,1)**2+transverse),mask=selected)/norm
          if(.not.ieee_is_finite(total))error stop 'nonfinite leakage'
          print '(a,i3,f7.3,i3,i10,es21.12)','ZERO_REGION ',levelmin,aexp,k,count(selected),sqrt(total)
          cycle
       endif
       total=sum(m%volume*((acc(:,1)-exact)**2+transverse),mask=selected)/norm
       base2=sum(m%volume*bias**2,mask=selected)/norm
       side2=sum(m%volume*transverse,mask=selected)/norm
       amr2=sum(m%volume*extra**2,mask=selected)/norm+side2
       cross=2d0*sum(m%volume*bias*extra,mask=selected)/norm
       if(.not.all(ieee_is_finite([total,base2,amr2,cross,side2])))error stop 'nonfinite force split'
       if(abs(total-base2-amr2-cross)>1d-11*total)error stop 'force split closure'
       print '(a,i3,f7.3,i3,i10,5es21.12)','FORCE_SPLIT ',levelmin,aexp,k,count(selected), &
            sqrt(total),sqrt(base2),sqrt(amr2),sqrt(side2),cross
    enddo
  end subroutine

  subroutine check_publication(m)
    type(composite_mesh_t),intent(in) :: m
    real(dp) :: density(m%n),saved_n(m%n),saved_q(m%n),saved_force(m%n,3),saved_rho(m%n),lap(m%n)
    real(dp) :: g_n(m%n),g_q(m%n),error2(m%n),p,a0,err(2),rn,rph
    integer :: step,face,l,r,k,lev,g,c,parent,child,children(8),ierr
    logical :: interface(m%n,2)
    ! The GRAFIC header rounds Omega_m to binary32. The namelist retains Omega_b.
    cosmo=.true.;omega_b=omega_m;omega_m=real(real(omega_b,sp),dp);filetype='grafic'
    use_mond=.true.;mond_type=1;use_fftw=.true.
    hydro=.true.;static=.true.;nremap=0;nsubcycle=1
    allocate(phi(size(son)),phi_old(size(son)),rho(size(son)),f(size(son),3),uold(size(son),1))
    density=1d0-(compact_force(m%center(1,:)+0.5d0*m%width)- &
         compact_force(m%center(1,:)-0.5d0*m%width))/m%width
    if(minval(density)<=0d0.or.abs(sum(density*m%volume)-1d0)>1d-12)error stop 'compact source'
    smallr=0.9d0
    if(minval(density)>=smallr)error stop 'fixture must exercise raw prescribed gas below the hydro floor'
    uold=0d0;uold(m%cell,1)=density
    phi=0d0;phi_old=0d0;rho=0d0;f=0d0
    interface=.false.
    do face=1,m%nface
       l=m%left(face);r=m%right(face)
       if(m%level(l)==m%level(r))cycle
       k=1+min(m%level(l),m%level(r))-levelmin
       interface(l,k)=.true.;interface(r,k)=.true.
    enddo
    if(any(count(interface,dim=1)==0))error stop 'missing interface level pair'
    do step=1,size(epochs)
       aexp=epochs(step);nstep_coarse=step-1;t=real(step-1,dp)
       call qumond_history_enter(1,levelmin)
       call qumond_publish_fixed_source()
       if(.not.all(qh_valid(:,levelmin:nlevelmax)).or.any(qh_epoch(:,levelmin:nlevelmax)/=nstep_coarse)) &
            error stop 'missing potential on a published level'
       if(any(qh_time(:,levelmin:nlevelmax)/=t).or.any(qh_old_time(:,levelmin:nlevelmax)/=0d0)) &
            error stop 'published source times'
       if(any(qh_current(m%cell,2)/=phi(m%cell)))error stop 'published Q potential'
       p=1.5d0*omega_m*aexp
       if(step==2)then
          if(any(qh_previous(m%cell,1)/=saved_n).or.any(phi_old(m%cell)/=saved_q))error stop 'previous source epoch'
          if(maxval(abs(qh_current(m%cell,1)-saved_n*epochs(2)/epochs(1)))>1d-7*maxval(abs(saved_n))) &
               error stop 'Newtonian potential at second epoch'
       endif
       saved_n=qh_current(m%cell,1);saved_q=phi(m%cell);saved_force=f(m%cell,:);saved_rho=rho(m%cell)
       call composite_apply(m,saved_n,lap,ierr)
       if(ierr/=0)error stop 'Newtonian source reconstruction'
       rn=sqrt(sum(m%volume*(lap/p-(density-1d0))**2)/sum(m%volume*(density-1d0)**2))
       call composite_apply(m,saved_q-saved_n,lap,ierr)
       if(ierr/=0)error stop 'phantom source reconstruction'
       rph=sqrt(sum(m%volume*(lap/p-(rho(m%cell)-density))**2)/sum(m%volume*(rho(m%cell)-density)**2))
       if(.not.all(ieee_is_finite([rn,rph])).or.max(rn,rph)>2d-8)error stop 'published density normalization'

       a0=a0_mond*3.08d24*aexp**3/(1d12*h0*boxlen_ini)
       g_n=p*compact_force(m%center(1,:))
       g_q=0.5d0*(1d0+sqrt(1d0+4d0/sqrt((g_n/a0)**2+0.25d0)))*g_n
       error2=(saved_force(:,1)-g_q)**2+saved_force(:,2)**2+saved_force(:,3)**2
       do k=1,2
          err(k)=sqrt(sum(m%volume*error2,mask=interface(:,k))/sum(m%volume*g_q**2,mask=interface(:,k)))
       enddo
       if(.not.all(ieee_is_finite(err)).or.any(err>0.5d0))error stop 'published compact force'
       if(levelmin==4.and.any(err>0.15d0))error stop 'refined compact force regression'

       if(split_enabled)call split_error(m,saved_force,g_q,p,a0,interface)

       ! Restore the hierarchy as the refined-level gravity hook does after rho_fine.
       phi=-1d0;rho=-1d0;f=-1d0
       do lev=levelmin+1,nlevelmax
          call qumond_history_enter(1,lev)
          call qumond_restore_published()
       enddo
       if(any(phi(m%cell)/=saved_q).or.any(f(m%cell,:)/=saved_force).or.any(rho(m%cell)/=saved_rho)) &
            error stop 'restored leaf fields'
       if(abs(rho(1)-1d0)>1d-12)error stop 'restricted box density'
       do lev=1,nlevelmax-1
          do g=1,active(lev)%ngrid
             do c=1,8
                parent=ICELL_OF(active(lev)%igrid(g),c)
                if(son(parent)==0)cycle
                do child=1,8
                   children(child)=ICELL_OF(son(parent),child)
                enddo
                if(abs(rho(parent)-sum(rho(children))/8)>1d-13.or. &
                     abs(phi(parent)-sum(phi(children))/8)>1d-13.or. &
                     any(abs(f(parent,:)-sum(f(children,:),dim=1)/8)>1d-13))error stop 'covered cell restriction'
             enddo
          enddo
       enddo
       print '(a,2i8,f7.3,4es13.5)','three levels: base, leaves, a, interface errors, N/phantom source residuals ', &
            levelmin,m%n,aexp,err,rn,rph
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

    ! A positive perturbation whose volume mean is too small to add to
    ! unity in binary64. Its periodic source still has a resolved shape.
    cosmo=.true.
    density=1d0
    density(1)=1d0+2d0**(-46)
    reference_n=density-1d0
    reference_n=p_ref*(reference_n-sum(reference_n*m%volume)/sum(m%volume))
    pn=0d0;pq=0d0
    call qumond_fixed_epoch_fields(m,density,pn,pq,.false.,ph,p_used,a0_used,ext,iterations,residual,balance)
    call composite_apply(m,pn,lap,ierr)
    if(ierr/=0)error stop 'weak source Laplacian'
    source_error=sqrt(sum(m%volume*(lap-reference_n)**2)/sum(m%volume*reference_n**2))
    if(.not.ieee_is_finite(source_error).or.source_error>1.1d-9)error stop 'weak source residual'
    ! An incompatible direct solver input must still fail, even at this scale.
    pn=0d0
    call composite_solve(m,p_ref*(density-1d0),pn,1d-9,1200,40,iterations(1),residual(1),ierr)
    if(ierr/=4)error stop 'incompatible periodic input accepted'
    print '(a,es12.3)','PASS weak contrast and direct compatibility guard ',source_error
  end subroutine
end program
