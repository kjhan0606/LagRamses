!################################################################
!################################################################
! Fuzzy Dark Matter (FDM) Schrödinger-Poisson time integrator
!
! DKD operator splitting per level:
!   1. Half Drift (kinetic): exp(-i hbar k^2 dt/4a^2) in k-space (base)
!                         or FD Laplacian (refined levels)
!   2. Full Kick (potential): exp(-i Phi dt / hbar) in real space
!   3. Half Drift (kinetic): same as step 1
!
! Base level (levelmin): FFT kinetic operator (spectral accuracy)
! Fine levels (>levelmin): Explicit FD kinetic operator
!################################################################
subroutine fdm_step(ilevel)
  use amr_commons
  use poisson_commons
  use fdm_commons
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer,intent(in)::ilevel

  real(dp)::dt_loc,dt_cfl,dt_sub
  real(dp)::yw0,yw1
  real(dp)::dtheta_max,dx_hjm
  integer::nsub_hjm,isub_hjm

  if(.not.use_fdm) return
  if(numbtot(1,ilevel)==0) return

  dt_loc = dtnew(ilevel)

  ! ---- Hybrid HJM: fluid solver on coarse levels ----
  if(fdm_use_hjm .and. ilevel < fdm_first_wave_level) then
     if(timer_report_interval>0) call timer('fdm-hjm','start')
#ifdef FDMDEBUG
     call fdm_mass_check('hjm-entry',ilevel)
#endif
     ! CFL guard: newly refined levels inherit parent dt which may violate CFL.
     ! The advective bound uses the seam-mirror + C1-filtered phase gradient
     ! (fdm_vmax_level), the same measure newdt_fine applies to dtnew. The older
     ! fdm_hjm_local_cfl differenced the action across the fluid-wave seam and
     ! manufactured a spurious grad(S), which force-subcycled the whole base
     ! level about ten times without cause.
     call fdm_vmax_level(ilevel, dtheta_max)
     dt_cfl = 1.0d30
     if(dtheta_max > 0.0d0) then
        dx_hjm = 0.5d0**ilevel * boxlen / dble(icoarse_max - icoarse_min + 1)
        dt_cfl = fdm_courant * dx_hjm / (hbar_code * dtheta_max)
     end if
     nsub_hjm = 1
     if(dt_cfl > 0.0d0 .and. dt_loc > dt_cfl) then
        nsub_hjm = min(ceiling(dt_loc / dt_cfl), 10000)
        if(myid==1) then
           write(*,'(A,I2,A,I6,A,ES10.3,A,ES10.3)') &
              ' HJM_SUBCYCLE: lv=',ilevel,' nsub=',nsub_hjm, &
              ' dt_loc=',dt_loc,' dt_cfl=',dt_cfl
        end if
     end if
     dt_sub = dt_loc / dble(nsub_hjm)
     if((.not.memory_balance).and.lb_timing_interval>0)then
        if(mod(nstep_coarse,lb_timing_interval)==0) &
             lb_hjm_subcycle_loc(ilevel)=lb_hjm_subcycle_loc(ilevel)+ &
             int(nsub_hjm,kind=8)
     end if
     do isub_hjm = 1, nsub_hjm
        call fdm_hjm_step(ilevel, dt_sub)
     end do
#ifdef FDMDEBUG
     call fdm_mass_check('hjm-exit',ilevel)
#endif
     call timer('fdm-ghost','start')
     call make_virtual_fine_dp(psi_re(1), ilevel)
     call make_virtual_fine_dp(psi_im(1), ilevel)
     call timer('particles','start')
     return
  end if

  ! ---- Schrödinger wave solver (existing) ----
#ifdef FDMDEBUG
  call fdm_mass_check('fdm-entry',ilevel)
#endif
  if(fdm_split_order == 4) then
     yw1 = 1.0d0/(2.0d0 - 2.0d0**(1.0d0/3.0d0))
     yw0 = 1.0d0 - 2.0d0*yw1
     call fdm_drift(ilevel, 0.5d0*yw1*dt_loc)
     call timer('fdm-kick','start')
     call fdm_kick (ilevel,        yw1*dt_loc)
     call fdm_drift(ilevel, 0.5d0*(yw1+yw0)*dt_loc)
     call timer('fdm-kick','start')
     call fdm_kick (ilevel,        yw0*dt_loc)
     call fdm_drift(ilevel, 0.5d0*(yw0+yw1)*dt_loc)
     call timer('fdm-kick','start')
     call fdm_kick (ilevel,        yw1*dt_loc)
     call fdm_drift(ilevel, 0.5d0*yw1*dt_loc)
  else
     if(allocated(fdm_parent_credit))fdm_predictor_fraction=(fdm_child_elapsed+0.25d0*dt_loc)/fdm_parent_cap
     call fdm_drift(ilevel, 0.5d0*dt_loc)
#ifdef FDMDEBUG
     call fdm_mass_check('after-drift-1',ilevel)
#endif
     call timer('fdm-kick','start')
     call fdm_kick(ilevel, dt_loc)
#ifdef FDMDEBUG
     call fdm_mass_check('after-kick',ilevel)
#endif
     if(allocated(fdm_parent_credit))fdm_predictor_fraction=(fdm_child_elapsed+0.75d0*dt_loc)/fdm_parent_cap
     call fdm_drift(ilevel, 0.5d0*dt_loc)
#ifdef FDMDEBUG
     call fdm_mass_check('after-drift-2',ilevel)
#endif
  end if

  call timer('fdm-ghost','start')
  call make_virtual_fine_dp(psi_re(1), ilevel)
  call make_virtual_fine_dp(psi_im(1), ilevel)

  call timer('particles','start')

end subroutine fdm_step

! Predict the HJM boundary without committing any coarse mass or action.
! The accepted child intervals, including the second child's new CFL,
! determine the duration of the final parent step.
subroutine fdm_advance_wave_child(ilevel,icycle,clock_log)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel,icycle
  logical,intent(in)::clock_log
  integer::parent,ntot,i,j,ind,icell
  real(dp),allocatable::start_rho(:),start_action(:)

  parent=ilevel-1
  if(icycle==1)then
     if(allocated(fdm_parent_credit))call clean_stop
     fdm_parent_cap=dtnew(parent)
     fdm_child_elapsed=0.0d0
     fdm_child_calls=0
     ntot=ncoarse+twotondim*ngridmax
     allocate(fdm_parent_rho_pred(ntot),fdm_parent_action_pred(ntot),fdm_parent_credit(ntot))
     allocate(fdm_parent_cells(twotondim*active(parent)%ngrid))
     allocate(fdm_parent_start_phi(size(fdm_parent_cells)),start_rho(size(fdm_parent_cells)), &
          start_action(size(fdm_parent_cells)))
     j=0
     do ind=1,twotondim
        do i=1,active(parent)%ngrid
           j=j+1
           fdm_parent_cells(j)=ICELL_OF(active(parent)%igrid(i),ind)
        end do
     end do
     start_rho=psi_re(fdm_parent_cells)
     start_action=psi_im(fdm_parent_cells)
     fdm_parent_start_phi=phi(fdm_parent_cells)
     call fdm_step(parent)
     fdm_parent_rho_pred=psi_re(1:ntot)
     fdm_parent_action_pred=psi_im(1:ntot)
     psi_re(fdm_parent_cells)=start_rho
     psi_im(fdm_parent_cells)=start_action
     fdm_parent_credit=0.0d0
  end if
  if(.not.allocated(fdm_parent_credit))call clean_stop
  if(icycle/=fdm_child_calls+1.or.dtnew(ilevel)<=0.0d0.or.dtnew(ilevel)>0.5d0*fdm_parent_cap)then
     if(myid==1)write(*,*)'ERROR: invalid accepted FDM child interval'
     call clean_stop
  end if
  call fdm_restrict(parent)
  call make_virtual_fine_dp(psi_re(1),parent)
  call make_virtual_fine_dp(psi_im(1),parent)
  if(clock_log)write(*,'(A,1X,3(I0,1X),ES25.16E3)') &
       'RAR_FDM_CHILD_DT_V1',nstep_coarse,ilevel,icycle,dtnew(ilevel)
  call fdm_step(ilevel)
  fdm_child_elapsed=fdm_child_elapsed+dtnew(ilevel)
  fdm_child_calls=fdm_child_calls+1
end subroutine fdm_advance_wave_child

subroutine fdm_finish_hjm_subcycle(ilevel,clock_log)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer,intent(in)::ilevel
  logical,intent(in)::clock_log
  integer::j,icell,info
  real(dp)::before,after,volume,density_diff,local(4),global(4)
  real(dp),allocatable::saved_phi(:)

  if(.not.allocated(fdm_parent_credit))call clean_stop
  if(fdm_child_calls/=2.or.dtnew(ilevel)/=fdm_child_elapsed)then
     if(myid==1)write(*,*)'ERROR: FDM parent interval differs from its two accepted children'
     call clean_stop
  end if
  ! Run the accepted step from the unadvanced coarse state. The start
  ! potential is the one used by the predictor even if fine gravity
  ! work has used the parent storage in the meantime.
  saved_phi=phi(fdm_parent_cells)
  phi(fdm_parent_cells)=fdm_parent_start_phi
  call fdm_step(ilevel)
  phi(fdm_parent_cells)=saved_phi
  local=0.0d0
  volume=(0.5d0**ilevel * boxlen / dble(icoarse_max-icoarse_min+1))**ndim
  do j=1,size(fdm_parent_cells)
     icell=fdm_parent_cells(j)
     if(fdm_parent_credit(icell)==0.0d0)cycle
     if(son(icell)/=0)then
        local(4)=local(4)+1.0d0
        cycle
     end if
     before=psi_re(icell)
     density_diff=fdm_parent_credit(icell)
     after=before+density_diff
     if(after<1.0d-15)then
        local(4)=local(4)+1.0d0
        cycle
     end if
     psi_re(icell)=after
     local(1)=local(1)+density_diff*volume
     local(2)=local(2)+(after-before)*volume
     local(3)=local(3)+abs(after-before-density_diff)*volume
  end do
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(local,global,size(local),MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#else
  global=local
#endif
  if(global(4)/=0.0d0)then
     if(myid==1)write(*,*)'ERROR: FDM subcycle parent credit would be clipped or discarded'
     call clean_stop
  end if
  if(clock_log)write(*,'(A,1X,2(I0,1X),5(ES25.16E3,1X))') &
       'RAR_FDM_PARENT_DT_V1', nstep_coarse,ilevel,dtnew(ilevel),fdm_child_elapsed,global(1:3)
  deallocate(fdm_parent_credit,fdm_parent_rho_pred,fdm_parent_action_pred,fdm_parent_cells,fdm_parent_start_phi)
end subroutine fdm_finish_hjm_subcycle
!################################################################
!################################################################
! Kinetic operator (Drift): exp(-i hbar/(2a^2) nabla^2 dt)
!
! Base level: FFT (spectral)
! Fine levels: explicit FD with 7-point Laplacian
!################################################################
subroutine fdm_drift(ilevel, dt_half)
  use amr_commons
  use poisson_commons
  use fdm_commons
  implicit none
  integer,intent(in)::ilevel
  real(dp),intent(in)::dt_half

#ifdef USE_FFTW
  if(ilevel == levelmin) then
     call fdm_drift_fft_reflux(ilevel, dt_half)
     return
  end if
#endif
  call fdm_drift_fd(ilevel, dt_half)

end subroutine fdm_drift
!################################################################
!################################################################
! The base FFT evolves the complete uniform level, including parent cells that
! are replaced by finer leaves in the AMR composite solution.  Without a
! correction, FFT flux into/out of those parents changes the unrefined base
! mass while the corresponding refined mass is left unchanged.  Transfer each
! refined parent's amplitude change down its complete fine subtree before the
! fine level advances.  The propagation follows active child grids one level
! at a time and uses the normal virtual exchange at every ownership boundary.
! It is therefore exact after load balancing as well as before it.
!################################################################
#ifdef USE_FFTW
subroutine fdm_drift_fft_reflux(ilevel, dt_half)
  use amr_commons
  use poisson_commons
  use fdm_commons
  use morton_hash, only: morton_nbor_grid
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer,intent(in)::ilevel
  real(dp),intent(in)::dt_half

  integer::child_level,igrid_child,icell_child,icell_parent
  integer::ind_child,i,nchild,nchild_global,info
  real(dp),dimension(:),allocatable::rho_parent_old,rho_parent_next
  real(dp)::rho_old,rho_new,scale_amp,reflux_tol
  logical::transfer_audit
  character(len=8)::audit_env
  integer::audit_status,audit_region,face
  real(dp)::parent_volume,child_volume,old_re,old_im,delta_child,initial_child
  real(dp)::expected,applied,input_offset,predicted_offset
  real(dp)::audit_local(8,2),audit_global(8,2)
#ifdef FDMDEBUG
  real(dp)::max_scale_loc,max_scale_glob
#endif

  call get_environment_variable('RAR_FDM_FFT_REFLUX_AUDIT',audit_env,status=audit_status)
  transfer_audit = audit_status == 0 .and. trim(audit_env) == '1'
  if(transfer_audit)then
     if(fdm_use_hjm.or.ilevel/=levelmin.or.nlevelmax/=levelmin+1.or..not.ic_refmap_fixed)then
        if(myid==1)write(*,*)'ERROR: FFT transfer audit requires an all-wave fixed two-level mesh'
        call clean_stop
     end if
     parent_volume=(0.5d0**ilevel*boxlen/dble(icoarse_max-icoarse_min+1))**ndim
     child_volume=parent_volume/dble(twotondim)
     audit_local=0.0d0
  end if

  if(ilevel >= nlevelmax) then
     call fdm_drift_fft(ilevel,dt_half)
     return
  end if

  nchild = active(ilevel+1)%ngrid
  nchild_global = nchild
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(nchild,nchild_global,1,MPI_INTEGER,MPI_SUM, &
       MPI_COMM_WORLD,info)
#endif
  if(nchild_global == 0) then
     call fdm_drift_fft(ilevel,dt_half)
     return
  end if

  ! A child grid may be owned by a different rank than its parent cell.  Sync
  ! the parent field, then save one density per locally owned child grid.  This
  ! compact array is the only persistent scratch needed for each level.
  if(fdm_ghost2) then
     call make_virtual_fine_dp2(psi_re(1),psi_im(1),ilevel)
  else
     call make_virtual_fine_dp(psi_re(1),ilevel)
     call make_virtual_fine_dp(psi_im(1),ilevel)
  end if
  allocate(rho_parent_old(nchild))
  do i=1,nchild
     igrid_child = active(ilevel+1)%igrid(i)
     icell_parent = father(igrid_child)
     rho_parent_old(i) = psi_re(icell_parent)**2 + psi_im(icell_parent)**2
  end do

  call fdm_drift_fft(ilevel,dt_half)

  if(fdm_fft_uniform_transfer_probe)then
     call fdm_fft_uniform_transfer(ilevel,dt_half,nchild,rho_parent_old)
     deallocate(rho_parent_old)
     return
  end if

  if(fdm_ghost2) then
     call make_virtual_fine_dp2(psi_re(1),psi_im(1),ilevel)
  else
     call make_virtual_fine_dp(psi_re(1),ilevel)
     call make_virtual_fine_dp(psi_im(1),ilevel)
  end if

#ifdef FDMDEBUG
  max_scale_loc = 0.0d0
#endif
  do child_level=ilevel+1,nlevelmax
     nchild = active(child_level)%ngrid

     ! Save the next generation's parent density before changing this level.
     ! A sync is required because father(grid) can be a virtual cell whose
     ! physical owner was updated by restriction after the preceding step.
     if(child_level < nlevelmax) then
        if(fdm_ghost2) then
           call make_virtual_fine_dp2(psi_re(1),psi_im(1),child_level)
        else
           call make_virtual_fine_dp(psi_re(1),child_level)
           call make_virtual_fine_dp(psi_im(1),child_level)
        end if
        allocate(rho_parent_next(active(child_level+1)%ngrid))
        do i=1,active(child_level+1)%ngrid
           igrid_child = active(child_level+1)%igrid(i)
           icell_parent = father(igrid_child)
           rho_parent_next(i) = psi_re(icell_parent)**2 + &
                psi_im(icell_parent)**2
        end do
     end if

     do i=1,nchild
        igrid_child = active(child_level)%igrid(i)
        icell_parent = father(igrid_child)
        rho_old = rho_parent_old(i)
        rho_new = psi_re(icell_parent)**2 + psi_im(icell_parent)**2
        reflux_tol = 1.0d-30*max(1.0d0,rho_new)
        if(rho_old > reflux_tol) then
           scale_amp = sqrt(rho_new/rho_old)
        else if(rho_new <= reflux_tol) then
           scale_amp = 1.0d0
        else
           write(*,'(A,I8,A,I4,A,I12,2(A,ES20.12))') &
                ' FATAL FDM FFT reflux: rank=',myid,' level=',child_level, &
                ' parent=',icell_parent,' rho_old=',rho_old, &
                ' rho_new=',rho_new
           call clean_stop
        end if
#ifdef FDMDEBUG
        max_scale_loc = max(max_scale_loc,abs(scale_amp-1.0d0))
#endif
        delta_child=0.0d0
        initial_child=0.0d0
        do ind_child=1,twotondim
           icell_child = ICELL_OF(igrid_child,ind_child)
           if(transfer_audit)then
              old_re=psi_re(icell_child)
              old_im=psi_im(icell_child)
              initial_child=initial_child+old_re**2+old_im**2
           end if
           psi_re(icell_child) = psi_re(icell_child)*scale_amp
           psi_im(icell_child) = psi_im(icell_child)*scale_amp
           if(transfer_audit)then
              delta_child=delta_child+(psi_re(icell_child)-old_re)*(psi_re(icell_child)+old_re) &
                   +(psi_im(icell_child)-old_im)*(psi_im(icell_child)+old_im)
           end if
        end do
        if(transfer_audit)then
           ! Regions 1 and 2 are octs at the exposed patch face and in its interior.
           audit_region=2
           do face=1,2*ndim
              if(morton_nbor_grid(igrid_child,child_level,face)==0) audit_region=1
           end do
           expected=(rho_new-rho_old)*parent_volume
           applied=delta_child*child_volume
           input_offset=initial_child*child_volume-rho_old*parent_volume
           predicted_offset=0.0d0
           if(rho_old>reflux_tol) predicted_offset=input_offset*(rho_new-rho_old)/rho_old
           audit_local(:,audit_region)=audit_local(:,audit_region)+[1.0d0,expected,abs(expected), &
                applied,abs(applied),abs(applied-expected),abs(input_offset),abs(applied-expected-predicted_offset)]
        end if
     end do

     if(fdm_ghost2) then
        call make_virtual_fine_dp2(psi_re(1),psi_im(1),child_level)
     else
        call make_virtual_fine_dp(psi_re(1),child_level)
        call make_virtual_fine_dp(psi_im(1),child_level)
     end if

     deallocate(rho_parent_old)
     if(child_level < nlevelmax) then
        call move_alloc(rho_parent_next,rho_parent_old)
     end if
  end do

  if(transfer_audit)then
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(audit_local,audit_global,size(audit_local),MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#else
     audit_global=audit_local
#endif
     if(myid==1)then
        do audit_region=1,2
           write(*,'(A,1X,3(I0,1X),*(ES25.16E3,1X))') 'RAR_FDM_FFT_TRANSFER_V1', &
                nstep_coarse,ilevel,audit_region,dt_half,audit_global(:,audit_region)
        end do
     end if
  end if

#ifdef FDMDEBUG
  max_scale_glob = max_scale_loc
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(max_scale_loc,max_scale_glob,1,MPI_DOUBLE_PRECISION, &
       MPI_MAX,MPI_COMM_WORLD,info)
#endif
  if(myid == 1) write(*,'(A,I4,A,ES12.4)') &
       ' FDM_FFT_REFLUX base=',ilevel,' max_amplitude_scale_delta=', &
       max_scale_glob
#endif

end subroutine fdm_drift_fft_reflux

! Diagnostic redistribution only. Keep the total covered FFT mass and the
! phases, but replace individual parent ratios by one fine-patch factor.
subroutine fdm_fft_uniform_transfer(ilevel,dt_half,nchild,rho_parent_old)
  use amr_commons
  use fdm_commons
  use poisson_commons
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel,nchild
  real(dp),intent(in)::dt_half,rho_parent_old(nchild)
  integer::i,ichild,igrid,iparent,icell
  real(dp)::parent_old,parent_target,child_old,child_after,scale_amp,cell_mass
  real(dp)::parent_volume,child_volume,density_fft,density_new,delta,delta_l1,delta_sum,parent_factor

  parent_volume=(0.5d0**ilevel*boxlen/dble(icoarse_max-icoarse_min+1))**ndim
  child_volume=parent_volume/dble(twotondim)
  parent_old=sum(rho_parent_old)
  parent_target=0.0d0
  child_old=0.0d0
  do i=1,nchild
     igrid=active(ilevel+1)%igrid(i)
     iparent=father(igrid)
     parent_target=parent_target+psi_re(iparent)**2+psi_im(iparent)**2
     do ichild=1,twotondim
        icell=ICELL_OF(igrid,ichild)
        child_old=child_old+psi_re(icell)**2+psi_im(icell)**2
     end do
  end do
  parent_old=parent_old*parent_volume
  parent_target=parent_target*parent_volume
  child_old=child_old*child_volume
  if(.not.(child_old>0.0d0.and.parent_target>0.0d0 &
       .and.abs(parent_old-child_old)<=1.0d-11*child_old))then
     write(*,*)'ERROR: FFT uniform transfer has inconsistent pre-transfer patch mass'
     call clean_stop
  end if
  scale_amp=sqrt(parent_target/child_old)
  child_after=0.0d0
  delta_l1=0.0d0
  delta_sum=0.0d0
  do i=1,nchild
     igrid=active(ilevel+1)%igrid(i)
     iparent=father(igrid)
     density_fft=psi_re(iparent)**2+psi_im(iparent)**2
     cell_mass=0.0d0
     do ichild=1,twotondim
        icell=ICELL_OF(igrid,ichild)
        psi_re(icell)=psi_re(icell)*scale_amp
        psi_im(icell)=psi_im(icell)*scale_amp
        cell_mass=cell_mass+psi_re(icell)**2+psi_im(icell)**2
     end do
     density_new=cell_mass/dble(twotondim)
     if(.not.(density_fft>1.0d-30.and.density_new>1.0d-30))then
        write(*,*)'ERROR: FFT uniform transfer would encounter an undefined parent phase'
        call clean_stop
     end if
     parent_factor=sqrt(density_new/density_fft)
     psi_re(iparent)=psi_re(iparent)*parent_factor
     psi_im(iparent)=psi_im(iparent)*parent_factor
     child_after=child_after+cell_mass*child_volume
     delta=(density_new-density_fft)*parent_volume
     delta_l1=delta_l1+abs(delta)
     delta_sum=delta_sum+delta
  end do
  if(.not.(abs(child_after-parent_target)<=1.0d-11*parent_target))then
     write(*,*)'ERROR: FFT uniform transfer does not preserve the covered mass target'
     call clean_stop
  end if
  write(*,'(A,1X,2(I0,1X),*(ES25.16E3,1X))') 'RAR_FDM_FFT_UNIFORM_V1', &
       nstep_coarse,ilevel,dt_half,parent_old,child_old,parent_target,child_after,delta_sum,delta_l1
end subroutine fdm_fft_uniform_transfer
#endif
!################################################################
!################################################################
! FFT kinetic operator for base level (spectral accuracy)
! Applies exp(-i alpha k^2) to psi in Fourier space
! where alpha = hbar_code * dt / (2 a^2)
!################################################################
#ifdef USE_FFTW
subroutine fdm_drift_fft(ilevel, dt_half)
  use amr_commons
  use poisson_commons
  use fdm_commons
  use iso_c_binding
  use omp_lib
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  include 'fftw3.f03'

  integer,intent(in)::ilevel
  real(dp),intent(in)::dt_half

  ! Grid dimensions
  integer::fft_Nx, fft_Ny, fft_Nz, nx_loc
  integer(i8b)::N_total
  real(dp)::dx_fft, dx_kinetic, twopi, alpha
  real(dp)::denom, phase, cos_p, sin_p

  ! FFTW plans (cached) -- single complex-to-complex transform of psi.
  ! psi = psi_re + i*psi_im is ONE complex field; the drift multiplies its
  ! full spectrum by exp(i*phase). (The old two-R2C scheme was wrong: C2R
  ! re-imposes Hermitian symmetry, flipping exp(+i*phase)->exp(-i*phase) on
  ! the unstored half of k-space and making the result axis-dependent.)
  logical,save::fdm_fftw_init = .false.
  type(C_PTR),save::plan_fwd = C_NULL_PTR, plan_bwd = C_NULL_PTR
  integer,save::saved_Nx = 0

  ! Work arrays (cached)
  complex(C_DOUBLE_COMPLEX),allocatable,save::psi_3d(:), psi_hat(:)
  integer,allocatable,save::fft_map(:)

  ! Loop vars
  integer::igrid,ind,icell,ix,iy,iz,idx_3d,info
  integer(i8b)::idx_c
  real(dp)::cr, ci, new_re, new_im
  real(dp)::scale

  ! Grid dimensions
  fft_Nx = nx * 2**ilevel
  fft_Ny = ny * 2**ilevel
  fft_Nz = nz * 2**ilevel
  N_total = int(fft_Nx,i8b) * int(fft_Ny,i8b) * int(fft_Nz,i8b)
  dx_fft = 0.5d0**ilevel
  twopi = 2.0d0*acos(-1.0d0)
  nx_loc = icoarse_max - icoarse_min + 1
  scale = boxlen / dble(nx_loc)
  dx_kinetic = dx_fft * scale
  if(scale <= 0d0)then
     write(*,'(A)') 'ERROR: FDM FFT requires positive box scale'
     call fdm_fft_abort()
  endif

  ! This isolated trial has not validated the distributed non-unit-box path.
  if(ncpu>1.and.abs(scale-1d0)>1d-12)then
     if(myid==1)then
        write(*,'(A)') 'ERROR: non-unit-box FDM FFT MPI path is not validated'
        flush(6)
     endif
#ifndef WITHOUTMPI
     call MPI_BARRIER(MPI_COMM_WORLD,info)
#endif
     call fdm_fft_abort()
  endif

  ! Supercomoving time (dt_code = H0*dt/a^2) already absorbs the 1/a^2 of
  ! the comoving kinetic term: no aexp factor in code units.
  alpha = hbar_code * dt_half

#ifndef WITHOUTMPI
  ! Large-grid / multi-rank: distributed FFTW-MPI slab path (no full-grid
  ! ALLREDUCE). Mirrors the distributed Poisson solver; same 256^3 threshold.
  if(N_total >= 256_i8b**3 .and. ncpu > 1) then
     call fdm_drift_fft_distributed(ilevel, dt_half)
     return
  end if
#endif

  ! Initialize FFTW plans and work arrays (once)
  call timer('fdm-plan','start')
  if(.not.fdm_fftw_init .or. fft_Nx /= saved_Nx) then
     if(allocated(psi_3d))  deallocate(psi_3d, psi_hat, fft_map)
     allocate(psi_3d(1:N_total), psi_hat(1:N_total))
     allocate(fft_map(1:N_total))

     ! Build AMR cell -> flat 3D index map
     fft_map = 0
     do ind=1,twotondim
        igrid = headl(myid, ilevel)
        do while(igrid > 0)
           icell = ICELL_OF(igrid,ind)
           ix = int((xg(igrid,1) + (dble(iand(ind-1,1)) - 0.5d0)*dx_fft &
                - dble(icoarse_min)) / dx_fft) + 1
           iy = int((xg(igrid,2) + (dble(iand(ishft(ind-1,-1),1)) - 0.5d0)*dx_fft &
                - dble(jcoarse_min)) / dx_fft) + 1
           iz = int((xg(igrid,3) + (dble(iand(ishft(ind-1,-2),1)) - 0.5d0)*dx_fft &
                - dble(kcoarse_min)) / dx_fft) + 1
           if(ix<1.or.ix>fft_Nx.or.iy<1.or.iy>fft_Ny.or.iz<1.or.iz>fft_Nz)then
              write(*,'(A,3I10)') 'ERROR: FDM FFT grid index outside domain: ',ix,iy,iz
              call fdm_fft_abort()
           endif
           idx_3d = ix + (iy-1)*fft_Nx + (iz-1)*fft_Nx*fft_Ny
           if(fft_map(idx_3d)/=0)then
              write(*,'(A,I0)') 'ERROR: duplicate FDM FFT cell index ',idx_3d
              call fdm_fft_abort()
           endif
           fft_map(idx_3d) = icell
           igrid = next(igrid)
        end do
     end do
     if(ncpu==1.and.count(fft_map/=0,kind=i8b)/=N_total)then
        write(*,'(A,I0,A,I0)') 'ERROR: incomplete FDM FFT map ',count(fft_map/=0,kind=i8b),' / ',N_total
        call fdm_fft_abort()
     endif
     if(myid==1)write(*,'(A,I0,A,I0,A,ES24.16)') &
          'FDM_FFT_MAP local=',count(fft_map/=0,kind=i8b),' total=',N_total,' dx_kinetic=',dx_kinetic

     ! Create complex-to-complex forward / backward plans (full spectrum)
     if(c_associated(plan_fwd)) call dfftw_destroy_plan(plan_fwd)
     if(c_associated(plan_bwd)) call dfftw_destroy_plan(plan_bwd)
     call dfftw_plan_dft_3d(plan_fwd, fft_Nx, fft_Ny, fft_Nz, &
          psi_3d, psi_hat, FFTW_FORWARD, FFTW_MEASURE)
     call dfftw_plan_dft_3d(plan_bwd, fft_Nx, fft_Ny, fft_Nz, &
          psi_hat, psi_3d, FFTW_BACKWARD, FFTW_MEASURE)

     saved_Nx = fft_Nx
     fdm_fftw_init = .true.
  end if

  ! Step 1: Gather complex psi from AMR to flat 3D array
  ! ALLREDUCE for small grids (each rank has subset of cells)
  call timer('fdm-pack','start')
  psi_3d = (0.0d0, 0.0d0)
  do idx_3d=1,N_total
     icell = fft_map(idx_3d)
     if(icell > 0) then
        psi_3d(idx_3d) = cmplx(psi_re(icell), psi_im(icell), C_DOUBLE_COMPLEX)
     end if
  end do
#ifndef WITHOUTMPI
  if(ncpu > 1) then
     call timer('fdm-allreduce','start')
     call MPI_ALLREDUCE(MPI_IN_PLACE, psi_3d, int(N_total), &
          MPI_DOUBLE_COMPLEX, MPI_SUM, MPI_COMM_WORLD, info)
  end if
#endif

  ! Step 2: Forward FFT (C2C) of the full complex field
  call timer('fdm-fft-fwd','start')
  call dfftw_execute_dft(plan_fwd, psi_3d, psi_hat)

  ! Step 3: Apply kinetic phase rotation exp(i*phase) to the FULL spectrum.
  ! phi(k) is even in k, so cos() of the raw array index gives the correct
  ! discrete-Laplacian eigenvalue per axis (negative-k wraparound handled by cos).
  call timer('fdm-kphase','start')
  ! psi_hat(k) -> psi_hat(k) * exp(i*phase),  phase = 0.5*alpha*denom/dx^2
  ! denom = 2*sum_d [cos(2pi k_d/N_d) - 1]  (discrete Laplacian eigenvalue).
  ! Index runs over the FULL complex spectrum (no half-storage), so the phase
  ! is applied uniformly to every mode -- correct for a complex field.
  !$omp parallel do private(iz,iy,ix,idx_c,denom,phase, &
  !$omp&  cos_p,sin_p,cr,ci,new_re,new_im) schedule(static)
  do iz=0,fft_Nz-1
     do iy=0,fft_Ny-1
        do ix=0,fft_Nx-1
           idx_c = int(ix+1,i8b) + int(iy,i8b)*int(fft_Nx,i8b) &
                + int(iz,i8b)*int(fft_Nx,i8b)*int(fft_Ny,i8b)

           denom = 2.0d0*( cos(twopi*dble(ix)/dble(fft_Nx)) &
                         + cos(twopi*dble(iy)/dble(fft_Ny)) &
                         + cos(twopi*dble(iz)/dble(fft_Nz)) - 3.0d0 )

           ! Match the physical cell-width convention of the FD/CN drift.
           phase = 0.5d0 * alpha * denom / (dx_kinetic**2)
           cos_p = cos(phase)
           sin_p = sin(phase)

           cr = dble(psi_hat(idx_c)); ci = aimag(psi_hat(idx_c))
           new_re = cr*cos_p - ci*sin_p
           new_im = cr*sin_p + ci*cos_p
           psi_hat(idx_c) = cmplx(new_re, new_im, C_DOUBLE_COMPLEX)
        end do
     end do
  end do
  !$omp end parallel do

  ! Step 4: Inverse FFT (C2C)
  call timer('fdm-fft-bwd','start')
  call dfftw_execute_dft(plan_bwd, psi_hat, psi_3d)

  ! Step 5: Normalize (FFTW convention: unnormalized) and scatter back
  call timer('fdm-scatter','start')
  do idx_3d=1,N_total
     icell = fft_map(idx_3d)
     if(icell > 0) then
        psi_re(icell) = dble(psi_3d(idx_3d)) / dble(N_total)
        psi_im(icell) = aimag(psi_3d(idx_3d)) / dble(N_total)
     end if
  end do

end subroutine fdm_drift_fft

! The active patch's clean_stop finalizes MPI and executes a zero-status STOP.
! FFT safety failures must be visible to Slurm and must terminate every rank.
subroutine fdm_fft_abort()
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
  integer::ierr
  call MPI_ABORT(MPI_COMM_WORLD,2,ierr)
#endif
  error stop 2
end subroutine fdm_fft_abort
!################################################################
!################################################################
! Distributed FFTW-MPI kinetic drift for the base (uniform) level.
! psi = psi_re + i*psi_im is ONE complex field: sparse P2P slab scatter of
! (psi_re, psi_im) into a single complex slab buffer, full complex-to-complex
! FFT, pointwise phase rotation exp(i*phase) over the WHOLE spectrum, inverse
! C2C, sparse P2P gather back. NO full-grid MPI_ALLREDUCE; scales to large N^3.
! (A C2C transform of psi is the correct kinetic operator; the earlier
! two-R2C scheme was axis-dependent and wrong -- see fdm_drift_fft.)
!################################################################
subroutine fdm_drift_fft_distributed(ilevel, dt_half)
  use amr_commons
  use poisson_commons
  use fdm_commons
  use iso_c_binding
  use omp_lib
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  include 'fftw3-mpi.f03'

  integer,intent(in)::ilevel
  real(dp),intent(in)::dt_half

  ! Grid dimensions
  integer::fft_Nx, fft_Ny, fft_Nz
  integer(i8b)::N_total, N_complex
  real(dp)::dx_fft, dx2_fft, twopi, alpha

  ! Cached FFTW MPI state (single complex slab buffer: psi = re + i*im)
  logical,save::dist_init = .false.
  type(C_PTR),save::plan_fwd = C_NULL_PTR, plan_bwd = C_NULL_PTR
  integer,save::saved_Nx = 0, saved_Ny = 0, saved_Nz = 0
  type(C_PTR),save::p_c = C_NULL_PTR
  complex(C_DOUBLE_COMPLEX),pointer,save::cdata(:) => null()
  integer(C_INTPTR_T),save::loc_nx = 0, nx_start = 0   ! x-slab (input/output)
  integer(C_INTPTR_T),save::loc_ny = 0, ny_start = 0   ! y-slab (transposed spectrum)
  integer(C_INTPTR_T),save::alloc_local = 0
  integer,save::fftw_block = 0
  real(dp),allocatable,save::kfac(:)                   ! geometry-only k^2 factor

  ! Sparse P2P partner lists (cached)
  integer,allocatable,save::send_partners(:), recv_partners(:)
  integer,save::n_send = 0, n_recv = 0
  logical,save::partners_done = .false.
  real(dp),save::cached_xmin = -1.0d0, cached_xmax = -1.0d0
  integer,save::cached_block = 0
  real(dp),allocatable,save::cpubox_min(:), cpubox_max(:)

  ! Cached static cell->slab mapping (rebuilt only on grid/partition change).
  ! For the uniform levelmin=levelmax grid, Kx/idx_3d/dest_rank/slot/icell are
  ! all geometry-fixed; only psi values change between calls.
  integer,allocatable,save::pack_slot(:), pack_icell(:), pack_idx3d(:)
  logical,save::cache_done = .false.
  integer,save::cached_ngrid = -1, M_cache = 0
  integer(i8b),save::cached_mesh_epoch = -1_i8b

  ! Locals
  integer::igrid, ngrid_loc, igrid_amr, icell_amr
  integer::ind, ix, iy, iz, idx_3d, slab_real_size
  integer::Kx, Ky, Kz, kx_i, ky_i, kz_i
  integer::info, irank, ip, nreq, dest_rank, x_local
  integer::n_send_total, n_recv_total
  integer::m, slot
  integer(i8b)::map_bad_loc,map_bad_glob
  integer::slab_x_lo, slab_x_hi
  integer(i8b)::idx_c
  real(dp)::denom, phase, cos_p, sin_p
  real(dp)::my_xmin, my_xmax, recv_pos_lo, recv_pos_hi
  real(dp)::cr, ci
  logical::overlap, local_changed, global_changed

  integer,allocatable::sendcounts(:), sdispls(:), recvcounts(:), rdispls(:)
  integer,allocatable::send_idx(:), reqs(:), mpi_stat(:,:)
  real(dp),allocatable::sendbuf(:), recvbuf(:)
  real(dp),allocatable::sendbuf2(:), recvbuf2(:)   ! reverse path: (re,im) only

  ! Grid dimensions
  fft_Nx = nx * 2**ilevel
  fft_Ny = ny * 2**ilevel
  fft_Nz = nz * 2**ilevel
  N_total = int(fft_Nx,i8b) * int(fft_Ny,i8b) * int(fft_Nz,i8b)
  dx_fft  = 0.5d0**ilevel
  dx2_fft = dx_fft * dx_fft
  twopi   = 2.0d0*acos(-1.0d0)
  alpha   = hbar_code * dt_half   ! supercomoving time: no aexp factor

  call timer('fdm-plan','start')

  ! --- FFTW init (idempotent; Poisson solver may have already done it) ---
  if(.not. dist_init) then
     info = fftw_init_threads()
     call fftw_plan_with_nthreads(int(omp_get_max_threads(), C_INT))
     call fftw_mpi_init()
     dist_init = .true.
  end if

  ! --- Plan / buffer creation on size change ---
  if(fft_Nx /= saved_Nx .or. fft_Ny /= saved_Ny .or. fft_Nz /= saved_Nz) then
     if(c_associated(plan_fwd)) call fftw_destroy_plan(plan_fwd)
     if(c_associated(plan_bwd)) call fftw_destroy_plan(plan_bwd)
     if(c_associated(p_c)) call fftw_free(p_c)
     saved_Nx = fft_Nx; saved_Ny = fft_Ny; saved_Nz = fft_Nz

     ! Full complex C2C with TRANSPOSED ordering: input/output are x-slab
     ! distributed (first dim Nx), but the forward FFT leaves the spectrum
     ! TRANSPOSED (Ny-distributed, logical order Ny,Nx,Nz) -- this skips the
     ! transpose-back communication, halving the FFT all-to-all. The phase is
     ! applied in that transposed layout; the backward plan (TRANSPOSED_IN)
     ! consumes it and restores the x-slab layout.
     alloc_local = fftw_mpi_local_size_3d_transposed( &
          int(fft_Nx, C_INTPTR_T), int(fft_Ny, C_INTPTR_T), &
          int(fft_Nz, C_INTPTR_T), MPI_COMM_WORLD, &
          loc_nx, nx_start, loc_ny, ny_start)

     p_c = fftw_alloc_complex(alloc_local)
     call c_f_pointer(p_c, cdata, [int(alloc_local)])

     ! In-place complex forward/backward plans (transposed out/in).
     plan_fwd = fftw_mpi_plan_dft_3d( &
          int(fft_Nx, C_INTPTR_T), int(fft_Ny, C_INTPTR_T), int(fft_Nz, C_INTPTR_T), &
          cdata, cdata, MPI_COMM_WORLD, FFTW_FORWARD, &
          ior(FFTW_ESTIMATE, FFTW_MPI_TRANSPOSED_OUT))
     plan_bwd = fftw_mpi_plan_dft_3d( &
          int(fft_Nx, C_INTPTR_T), int(fft_Ny, C_INTPTR_T), int(fft_Nz, C_INTPTR_T), &
          cdata, cdata, MPI_COMM_WORLD, FFTW_BACKWARD, &
          ior(FFTW_ESTIMATE, FFTW_MPI_TRANSPOSED_IN))

     fftw_block = (fft_Nx + ncpu - 1) / ncpu

     ! Geometry-only k^2 factor for the TRANSPOSED (Ny-distributed) layout:
     !   idx_c = ky_local*(Nx*Nz) + kx*Nz + kz,  ky = ny_start+ky_local
     ! phase(k) = alpha * kfac(k);  kfac = 0.5*denom/dx^2.  k=0 -> identity.
     if(allocated(kfac)) deallocate(kfac)
     N_complex = int(loc_ny,i8b) * int(fft_Nx,i8b) * int(fft_Nz,i8b)
     allocate(kfac(0:N_complex-1))
     do ky_i = 0, int(loc_ny)-1
        iy = int(ny_start) + ky_i
        do kx_i = 0, fft_Nx-1
           do kz_i = 0, fft_Nz-1
              idx_c = int(ky_i,i8b)*int(fft_Nx,i8b)*int(fft_Nz,i8b) &
                    + int(kx_i,i8b)*int(fft_Nz,i8b) + int(kz_i,i8b)
              denom = 2.0d0*( cos(twopi*dble(kx_i)/dble(fft_Nx)) &
                            + cos(twopi*dble(iy)/dble(fft_Ny)) &
                            + cos(twopi*dble(kz_i)/dble(fft_Nz)) - 3.0d0 )
              kfac(idx_c) = 0.5d0 * denom / dx2_fft
           end do
        end do
     end do
  end if

  ! ================================================================
  ! Sparse P2P partner discovery (cached; recomputed on rebalance)
  ! ================================================================
  my_xmin = 1.0d0; my_xmax = 0.0d0
  ngrid_loc = active(ilevel)%ngrid
  do igrid = 1, ngrid_loc
     igrid_amr = active(ilevel)%igrid(igrid)
     my_xmin = min(my_xmin, xg(igrid_amr,1) - dx_fft)
     my_xmax = max(my_xmax, xg(igrid_amr,1) + dx_fft)
  end do
  if(ngrid_loc == 0) then
     my_xmin = 0.5d0; my_xmax = 0.5d0
  end if

  local_changed = (.not. partners_done .or. cached_xmin /= my_xmin .or. &
       cached_xmax /= my_xmax .or. cached_block /= fftw_block)
  call MPI_ALLREDUCE(local_changed, global_changed, 1, MPI_LOGICAL, &
       MPI_LOR, MPI_COMM_WORLD, info)
  if(global_changed) then
     if(.not. allocated(cpubox_min)) allocate(cpubox_min(ncpu))
     if(.not. allocated(cpubox_max)) allocate(cpubox_max(ncpu))
     call MPI_ALLGATHER(my_xmin, 1, MPI_DOUBLE_PRECISION, &
          cpubox_min, 1, MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, info)
     call MPI_ALLGATHER(my_xmax, 1, MPI_DOUBLE_PRECISION, &
          cpubox_max, 1, MPI_DOUBLE_PRECISION, MPI_COMM_WORLD, info)

     if(allocated(send_partners)) deallocate(send_partners)
     if(allocated(recv_partners)) deallocate(recv_partners)

     ! Send partners: FFTW slab owners whose x-range overlaps my domain
     n_send = 0
     do irank = 0, ncpu-1
        slab_x_lo = irank * fftw_block
        slab_x_hi = min((irank+1)*fftw_block, fft_Nx) - 1
        recv_pos_lo = (dble(slab_x_lo) - 0.5d0) / dble(fft_Nx)
        recv_pos_hi = (dble(slab_x_hi) + 1.5d0) / dble(fft_Nx)
        overlap = (cpubox_max(myid) > recv_pos_lo .and. cpubox_min(myid) < recv_pos_hi)
        if(recv_pos_lo < 0.0d0) overlap = overlap .or. (cpubox_max(myid) > recv_pos_lo+1.0d0)
        if(recv_pos_hi > 1.0d0) overlap = overlap .or. (cpubox_min(myid) < recv_pos_hi-1.0d0)
        if(overlap) n_send = n_send + 1
     end do
     allocate(send_partners(n_send))
     n_send = 0
     do irank = 0, ncpu-1
        slab_x_lo = irank * fftw_block
        slab_x_hi = min((irank+1)*fftw_block, fft_Nx) - 1
        recv_pos_lo = (dble(slab_x_lo) - 0.5d0) / dble(fft_Nx)
        recv_pos_hi = (dble(slab_x_hi) + 1.5d0) / dble(fft_Nx)
        overlap = (cpubox_max(myid) > recv_pos_lo .and. cpubox_min(myid) < recv_pos_hi)
        if(recv_pos_lo < 0.0d0) overlap = overlap .or. (cpubox_max(myid) > recv_pos_lo+1.0d0)
        if(recv_pos_hi > 1.0d0) overlap = overlap .or. (cpubox_min(myid) < recv_pos_hi-1.0d0)
        if(overlap) then
           n_send = n_send + 1
           send_partners(n_send) = irank
        end if
     end do

     ! Recv partners: RAMSES ranks whose domain overlaps my FFTW slab
     slab_x_lo = (myid-1) * fftw_block
     slab_x_hi = min(myid*fftw_block, fft_Nx) - 1
     recv_pos_lo = (dble(slab_x_lo) - 0.5d0) / dble(fft_Nx)
     recv_pos_hi = (dble(slab_x_hi) + 1.5d0) / dble(fft_Nx)
     n_recv = 0
     do irank = 1, ncpu
        overlap = (cpubox_max(irank) > recv_pos_lo .and. cpubox_min(irank) < recv_pos_hi)
        if(recv_pos_lo < 0.0d0) overlap = overlap .or. (cpubox_max(irank) > recv_pos_lo+1.0d0)
        if(recv_pos_hi > 1.0d0) overlap = overlap .or. (cpubox_min(irank) < recv_pos_hi-1.0d0)
        if(overlap) n_recv = n_recv + 1
     end do
     allocate(recv_partners(n_recv))
     n_recv = 0
     do irank = 1, ncpu
        overlap = (cpubox_max(irank) > recv_pos_lo .and. cpubox_min(irank) < recv_pos_hi)
        if(recv_pos_lo < 0.0d0) overlap = overlap .or. (cpubox_max(irank) > recv_pos_lo+1.0d0)
        if(recv_pos_hi > 1.0d0) overlap = overlap .or. (cpubox_min(irank) < recv_pos_hi-1.0d0)
        if(overlap) then
           n_recv = n_recv + 1
           recv_partners(n_recv) = irank - 1
        end if
     end do

     cached_xmin = my_xmin; cached_xmax = my_xmax
     cached_block = fftw_block; partners_done = .true.
  end if

  ! ================================================================
  ! Count cells per destination slab
  ! ================================================================
  allocate(sendcounts(0:ncpu-1), recvcounts(0:ncpu-1))
  allocate(sdispls(0:ncpu-1), rdispls(0:ncpu-1))
  sendcounts = 0; recvcounts = 0
  do igrid = 1, ngrid_loc
     igrid_amr = active(ilevel)%igrid(igrid)
     Kx = nint(xg(igrid_amr,1) * dble(fft_Nx))
     do ind = 1, twotondim
        ix = modulo(Kx - 1 + mod(ind-1,2), fft_Nx)
        dest_rank = min(ix / fftw_block, ncpu-1)
        sendcounts(dest_rank) = sendcounts(dest_rank) + 1
     end do
  end do

  ! Exchange counts (sparse P2P)
  nreq = 0
  allocate(reqs(n_send + n_recv))
  do ip = 1, n_recv
     nreq = nreq + 1
     call MPI_IRECV(recvcounts(recv_partners(ip)), 1, MPI_INTEGER, &
          recv_partners(ip), 711, MPI_COMM_WORLD, reqs(nreq), info)
  end do
  do ip = 1, n_send
     nreq = nreq + 1
     call MPI_ISEND(sendcounts(send_partners(ip)), 1, MPI_INTEGER, &
          send_partners(ip), 711, MPI_COMM_WORLD, reqs(nreq), info)
  end do
  if(nreq > 0) then
     allocate(mpi_stat(MPI_STATUS_SIZE, nreq))
     call MPI_WAITALL(nreq, reqs, mpi_stat, info)
     deallocate(mpi_stat)
  end if
  deallocate(reqs)

  sdispls(0) = 0; rdispls(0) = 0
  do irank = 1, ncpu-1
     sdispls(irank) = sdispls(irank-1) + sendcounts(irank-1)
     rdispls(irank) = rdispls(irank-1) + recvcounts(irank-1)
  end do
  n_send_total = sdispls(ncpu-1) + sendcounts(ncpu-1)
  n_recv_total = rdispls(ncpu-1) + recvcounts(ncpu-1)

  ! ================================================================
  ! (Re)build the static cell->slab mapping cache when the grid/partition
  ! changed. Stores, in cell-instance order, the absolute sendbuf slot, the
  ! slab idx_3d, and the AMR cell -- everything that does NOT depend on psi.
  ! ================================================================
  if(.not. cache_done .or. global_changed .or. ngrid_loc /= cached_ngrid .or. &
       amr_mesh_epoch /= cached_mesh_epoch) then
#ifdef FDMDEBUG
     if(myid == 1) write(*,'(A,I0,A,I0)') ' FDM FFT map rebuild: epoch ', &
          cached_mesh_epoch, ' -> ', amr_mesh_epoch
#endif
     if(allocated(pack_slot)) deallocate(pack_slot, pack_icell, pack_idx3d)
     M_cache = ngrid_loc * twotondim
     allocate(pack_slot(M_cache), pack_icell(M_cache), pack_idx3d(M_cache))
     allocate(send_idx(0:ncpu-1))
     send_idx = sdispls
     m = 0
     do igrid = 1, ngrid_loc
        igrid_amr = active(ilevel)%igrid(igrid)
        Kx = nint(xg(igrid_amr,1) * dble(fft_Nx))
        Ky = nint(xg(igrid_amr,2) * dble(fft_Ny))
        Kz = nint(xg(igrid_amr,3) * dble(fft_Nz))
        do ind = 1, twotondim
           ix = modulo(Kx - 1 + mod(ind-1,2),     fft_Nx)
           iy = modulo(Ky - 1 + mod((ind-1)/2,2), fft_Ny)
           iz = modulo(Kz - 1 + (ind-1)/4,        fft_Nz)
           dest_rank = min(ix / fftw_block, ncpu-1)
           x_local = ix - dest_rank * fftw_block
           idx_3d = x_local * fft_Ny * fft_Nz + iy * fft_Nz + iz
           icell_amr = ICELL_OF(igrid_amr,ind)
           m = m + 1
           pack_slot(m)  = send_idx(dest_rank)
           pack_idx3d(m) = idx_3d
           pack_icell(m) = icell_amr
           send_idx(dest_rank) = send_idx(dest_rank) + 1
        end do
     end do
     deallocate(send_idx)
     cached_ngrid = ngrid_loc
     cached_mesh_epoch = amr_mesh_epoch
     cache_done = .true.
  end if

#ifdef FDMDEBUG
  ! The cached AMR-cell indices are invalid after defrag even if the local
  ! grid count and spatial bounds happen to be unchanged.  Validate the
  ! production failure window so a stale map is caught before corrupting psi.
  if(nstep_coarse >= 269) then
     map_bad_loc = 0_i8b
     m = 0
     do igrid = 1, ngrid_loc
        igrid_amr = active(ilevel)%igrid(igrid)
        Kx = nint(xg(igrid_amr,1) * dble(fft_Nx))
        Ky = nint(xg(igrid_amr,2) * dble(fft_Ny))
        Kz = nint(xg(igrid_amr,3) * dble(fft_Nz))
        do ind = 1, twotondim
           ix = modulo(Kx - 1 + mod(ind-1,2),     fft_Nx)
           iy = modulo(Ky - 1 + mod((ind-1)/2,2), fft_Ny)
           iz = modulo(Kz - 1 + (ind-1)/4,        fft_Nz)
           dest_rank = min(ix / fftw_block, ncpu-1)
           x_local = ix - dest_rank * fftw_block
           idx_3d = x_local * fft_Ny * fft_Nz + iy * fft_Nz + iz
           icell_amr = ICELL_OF(igrid_amr,ind)
           m = m + 1
           if(pack_icell(m) /= icell_amr .or. pack_idx3d(m) /= idx_3d) &
                map_bad_loc = map_bad_loc + 1_i8b
        end do
     end do
     call MPI_ALLREDUCE(map_bad_loc, map_bad_glob, 1, MPI_INTEGER8, &
          MPI_SUM, MPI_COMM_WORLD, info)
     if(myid == 1) write(*,'(A,I0,A,I0,A,I0)') &
          ' FDM FFT map check: step=', nstep_coarse, ' epoch=', &
          amr_mesh_epoch, ' mismatch=', map_bad_glob
     if(map_bad_glob /= 0_i8b) call MPI_ABORT(MPI_COMM_WORLD, 913, info)
  end if
#endif

  ! ================================================================
  ! Pack (idx_3d, psi_re, psi_im) triples via the cached mapping.
  ! Each m writes a distinct sendbuf slot -> threadable, byte-identical.
  ! ================================================================
  call timer('fdm-pack','start')
  allocate(sendbuf(0:3*n_send_total-1))
  allocate(recvbuf(0:3*n_recv_total-1))
  !$omp parallel do private(slot) schedule(static)
  do m = 1, M_cache
     slot = pack_slot(m)
     sendbuf(3*slot)     = dble(pack_idx3d(m))
     sendbuf(3*slot + 1) = psi_re(pack_icell(m))
     sendbuf(3*slot + 2) = psi_im(pack_icell(m))
  end do
  !$omp end parallel do

  ! Counts/displs are kept in CELL units; forward ships 3 doubles/cell
  ! (idx_3d, re, im), reverse ships 2 doubles/cell (re, im).
  call timer('fdm-p2p','start')
  nreq = 0
  allocate(reqs(n_send + n_recv))
  do ip = 1, n_recv
     irank = recv_partners(ip)
     if(recvcounts(irank) > 0) then
        nreq = nreq + 1
        call MPI_IRECV(recvbuf(3*rdispls(irank)), 3*recvcounts(irank), &
             MPI_DOUBLE_PRECISION, irank, 712, MPI_COMM_WORLD, reqs(nreq), info)
     end if
  end do
  do ip = 1, n_send
     irank = send_partners(ip)
     if(sendcounts(irank) > 0) then
        nreq = nreq + 1
        call MPI_ISEND(sendbuf(3*sdispls(irank)), 3*sendcounts(irank), &
             MPI_DOUBLE_PRECISION, irank, 712, MPI_COMM_WORLD, reqs(nreq), info)
     end if
  end do
  if(nreq > 0) then
     allocate(mpi_stat(MPI_STATUS_SIZE, nreq))
     call MPI_WAITALL(nreq, reqs, mpi_stat, info)
     deallocate(mpi_stat)
  end if
  deallocate(reqs)

  ! Unpack into the single complex slab buffer (psi = re + i*im).
  ! Zeroing is a pure fill -> safe to thread. The scatter-add below stays
  ! SERIAL: it accumulates (+=) at ghost-overlap cells, so threading would
  ! both race and reorder the float sum, breaking byte-identity vs serial.
  !$omp parallel do schedule(static)
  do idx_c = 1_i8b, int(alloc_local,i8b)
     cdata(idx_c) = (0.0d0, 0.0d0)
  end do
  !$omp end parallel do
  do ix = 0, n_recv_total-1
     idx_3d = nint(recvbuf(3*ix))
     cdata(idx_3d + 1) = cdata(idx_3d + 1) &
          + cmplx(recvbuf(3*ix + 1), recvbuf(3*ix + 2), C_DOUBLE_COMPLEX)
  end do

  ! ================================================================
  ! Forward C2C FFT, phase rotation over full spectrum, inverse C2C
  ! ================================================================
  call timer('fdm-fft-fwd','start')
  call fftw_mpi_execute_dft(plan_fwd, cdata, cdata)

  call timer('fdm-kphase','start')
  N_complex = int(loc_ny,i8b) * int(fft_Nx,i8b) * int(fft_Nz,i8b)
  !$omp parallel do private(idx_c,phase,cos_p,sin_p,cr,ci) schedule(static)
  do idx_c = 0, N_complex-1
     phase = alpha * kfac(idx_c)
     cos_p = cos(phase); sin_p = sin(phase)
     cr = dble(cdata(idx_c+1)); ci = aimag(cdata(idx_c+1))
     cdata(idx_c+1) = cmplx(cr*cos_p - ci*sin_p, cr*sin_p + ci*cos_p, C_DOUBLE_COMPLEX)
  end do
  !$omp end parallel do

  call timer('fdm-fft-bwd','start')
  call fftw_mpi_execute_dft(plan_bwd, cdata, cdata)
  cdata = cdata / dble(N_total)

  ! ================================================================
  ! Reverse scatter: slab -> original AMR owners (values only, 2 doubles).
  ! idx_3d is NOT re-sent: data returns in the same per-rank order it was
  ! sent, and the unpack walks send_idx identically -- so the receiver maps
  ! each value back to its cell by ordering alone. Cuts reverse comm by 1/3.
  ! ================================================================
  call timer('fdm-p2p-rev','start')
  allocate(sendbuf2(0:2*n_send_total-1))
  allocate(recvbuf2(0:2*n_recv_total-1))
  ! Gather: each ix writes distinct recvbuf2 slots (no accumulation) -> safe
  ! to thread and byte-identical to serial.
  !$omp parallel do private(idx_3d) schedule(static)
  do ix = 0, n_recv_total-1
     idx_3d = nint(recvbuf(3*ix))
     recvbuf2(2*ix)     = dble(cdata(idx_3d + 1))
     recvbuf2(2*ix + 1) = aimag(cdata(idx_3d + 1))
  end do
  !$omp end parallel do
  nreq = 0
  allocate(reqs(n_send + n_recv))
  do ip = 1, n_send
     irank = send_partners(ip)
     if(sendcounts(irank) > 0) then
        nreq = nreq + 1
        call MPI_IRECV(sendbuf2(2*sdispls(irank)), 2*sendcounts(irank), &
             MPI_DOUBLE_PRECISION, irank, 713, MPI_COMM_WORLD, reqs(nreq), info)
     end if
  end do
  do ip = 1, n_recv
     irank = recv_partners(ip)
     if(recvcounts(irank) > 0) then
        nreq = nreq + 1
        call MPI_ISEND(recvbuf2(2*rdispls(irank)), 2*recvcounts(irank), &
             MPI_DOUBLE_PRECISION, irank, 713, MPI_COMM_WORLD, reqs(nreq), info)
     end if
  end do
  if(nreq > 0) then
     allocate(mpi_stat(MPI_STATUS_SIZE, nreq))
     call MPI_WAITALL(nreq, reqs, mpi_stat, info)
     deallocate(mpi_stat)
  end if
  deallocate(reqs)

  ! Unpack back into AMR cells via the cached mapping (same cell order as the
  ! pack). Each m writes a distinct icell -> threadable, byte-identical.
  call timer('fdm-scatter','start')
  !$omp parallel do private(slot) schedule(static)
  do m = 1, M_cache
     slot = pack_slot(m)
     psi_re(pack_icell(m)) = sendbuf2(2*slot)
     psi_im(pack_icell(m)) = sendbuf2(2*slot + 1)
  end do
  !$omp end parallel do

  deallocate(sendcounts, sdispls, recvcounts, rdispls)
  deallocate(sendbuf, recvbuf, sendbuf2, recvbuf2)

end subroutine fdm_drift_fft_distributed
#endif
!################################################################
!################################################################
! Finite-difference kinetic operator for AMR fine levels
! Crank-Nicolson implicit (unitary, unconditionally stable)
!
! Solves: (1 + i*alpha*L) psi^{n+1} = (1 - i*alpha*L) psi^n
! where alpha = hbar*dt/(4*a^2*dx^2), L = discrete Laplacian
!
! Implemented as fixed-point iteration (Jacobi):
!   psi^{k+1} = [(1-i*alpha*L)*psi^n - i*alpha*L_offdiag*psi^k] / (1+6*i*alpha)
! Converges in ~5-10 iterations for typical alpha.
! Falls back to explicit if alpha < 0.1 (CFL safe, explicit is faster).
!################################################################
subroutine fdm_drift_fd(ilevel, dt_half)
  use amr_commons
  use poisson_commons
  use fdm_commons
  implicit none
  integer,intent(in)::ilevel
  real(dp),intent(in)::dt_half

  ! Fine-level kinetic drift selector (fdm_kinetic key)
  !   0 = explicit FD with automatic sub-cycling (default, dx^2-stable)
  !   1 = Crank-Nicolson implicit (unconditionally stable; allows large dt)
  if(fdm_kinetic == 1) then
     call timer('fdm-drift-fd','start')
     call fdm_drift_fd_cn(ilevel, dt_half)
  else
     call timer('fdm-drift-fd','start')
     call fdm_drift_fd_explicit(ilevel, dt_half)
  end if

end subroutine fdm_drift_fd
!################################################################
! Crank-Nicolson (Cayley) implicit FD kinetic step, solved matrix-free
! by a complex BiCGSTAB Krylov iteration.
!
! Approximates exp(i*alpha*L) by (1 - i*g*L)^{-1}(1 + i*g*L), g=alpha/2,
! unitary (norm-preserving) and 2nd-order in dt for ANY alpha.
! L = 7-point Laplacian (sum_nbr - 6*center); alpha = hbar*dt/(2 a^2 dx^2).
!
! We solve  A x = b  for the leaf-cell unknowns (x = correction to psi^n):
!   A     = (1 + 6 i g) I - i g N        (N = sum of 6 same-level neighbours)
!   b     = (1 - 6 i g) psi^n + i g N[psi^n]
! Coarse-fine / physical boundaries are held at psi^n (Dirichlet); inter-rank
! leaf neighbours are coupled EXACTLY through make_virtual_fine_dp inside every
! matvec, so BiCGSTAB converges to the true distributed CN solution.
!
! Why BiCGSTAB instead of literal line-ADI: a tridiagonal line solve needs
! structured 1-D lines, which the octree + MPI domain decomposition does not
! provide (lines fragment at refinement and rank boundaries, and a parallel
! cyclic-tridiagonal solver would itself need outer iteration). BiCGSTAB
! reuses the existing matrix-free neighbour stencil + ghost exchange, converges
! in ~sqrt(cond(A)) iterations even for large g (where the old Jacobi sweep,
! spectral radius 6g/sqrt(1+36g^2) -> 1, stalled), and is fully parallel-exact.
!################################################################
subroutine fdm_drift_fd_cn(ilevel, dt_half)
  use amr_commons
  use poisson_commons
  use fdm_commons
  use morton_hash, only: morton_nbor_cell
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer,intent(in)::ilevel
  real(dp),intent(in)::dt_half

  integer::igrid,ind,icell,iter,nx_loc,ntot,i
  integer,parameter::max_iter=300
  real(dp)::dx,scale,dx_loc,alpha,g,cntol,bnorm,rnorm
  real(dp)::omr,omi,betr,beti,alr,ali,tr1,ti1
  complex(dp)::crho,crho_old,alp,om,bet,zrv,zts,ztt
  ! x = correction; r,rhat,p,v,s,t = BiCGSTAB work vectors (real/imag split
  ! so make_virtual_fine_dp can ghost-sync them like a grid array).
  real(dp),dimension(:),allocatable::br,bi,rr,ri,rhr,rhi,pr,pi
  real(dp),dimension(:),allocatable::vr,vi,sr,si,trr,tii,xr,xi
  ! Conservative boundary bookkeeping (hybrid)
  real(dp),dimension(:),allocatable::dmb
  integer::idim,inbor,icn,icpn
  real(dp)::cfac,vratio,psb_re,psb_im,drho_w,rho_old,sfac,gre,gim
  logical::gfound,flux_audit
  integer::flux_status,flux_face,flux_info
  character(len=8)::flux_env
  real(dp)::audit_mass(9),audit_face(2*ndim,3),audit_local(9+6*ndim),audit_global(9+6*ndim)
  real(dp)::audit_volume,audit_residual,audit_before,audit_after,audit_bound
  complex(dp)::audit_dot

  flux_audit = .false.
  if(fdm_use_hjm) then
     flux_env = ''
     call get_environment_variable('RAR_FDM_FLUX_AUDIT',flux_env,status=flux_status)
     flux_audit = flux_status == 0 .and. trim(flux_env) == '1'
  end if

  dx = 0.5d0**ilevel
  nx_loc = icoarse_max - icoarse_min + 1
  scale = boxlen / dble(nx_loc)
  dx_loc = dx * scale
  alpha = hbar_code * dt_half / (2.0d0 * dx_loc**2)
  g = 0.5d0 * alpha
  cntol = fdm_cn_tol
  ntot = ncoarse + twotondim*ngridmax

  allocate(br(ntot),bi(ntot),rr(ntot),ri(ntot),rhr(ntot),rhi(ntot))
  allocate(pr(ntot),pi(ntot),vr(ntot),vi(ntot),sr(ntot),si(ntot))
  allocate(trr(ntot),tii(ntot),xr(ntot),xi(ntot))

  ! The Krylov vectors use AMR cell indices, so their allocated extent follows
  ! ngridmax rather than the number of grids present on this level.  Zeroing
  ! every element touched sixteen capacity-sized arrays on every CN half-step;
  ! production runs deliberately leave substantial grid headroom, making most
  ! of that memory traffic useless.  Initialize all locally owned level cells
  ! instead.  Leaf entries are the Krylov unknowns, refined entries must remain
  ! zero, and make_virtual_fine_dp[2] overwrites the remote ghost entries before
  ! every matvec reads them.
  do ind=1,twotondim
!$omp parallel do private(i,igrid,icell) schedule(static)
     do i=1,active(ilevel)%ngrid
        igrid = active(ilevel)%igrid(i)
        icell = ICELL_OF(igrid,ind)
        br(icell)=0.0d0;  bi(icell)=0.0d0
        rr(icell)=0.0d0;  ri(icell)=0.0d0
        rhr(icell)=0.0d0; rhi(icell)=0.0d0
        pr(icell)=0.0d0;  pi(icell)=0.0d0
        vr(icell)=0.0d0;  vi(icell)=0.0d0
        sr(icell)=0.0d0;  si(icell)=0.0d0
        trr(icell)=0.0d0; tii(icell)=0.0d0
        xr(icell)=0.0d0;  xi(icell)=0.0d0
     end do
!$omp end parallel do
  end do

  ! b = (1-6ig)psi + ig N[psi] = A_{-g}[psi]   (boundary psi included;
  ! hybrid: coarse-fine ghosts enter b with weight 2, see cn_matvec)
  if(fdm_hjm_transverse_ghost)call fdm_validate_transverse_ghosts(ilevel)
  call cn_matvec(ilevel, -g, psi_re, psi_im, br, bi, 1)
  ! r0 = b - A_{g}[psi]  (x0 = 0 correction). Store A psi in r then subtract.
  call cn_matvec(ilevel,  g, psi_re, psi_im, rr, ri, 0)
  do ind=1,twotondim
!$omp parallel do private(i,igrid,icell) schedule(static)
     do i=1,active(ilevel)%ngrid
        igrid = active(ilevel)%igrid(i)
        icell = ICELL_OF(igrid,ind)
        if(son(icell) == 0) then
           rr(icell) = br(icell) - rr(icell)
           ri(icell) = bi(icell) - ri(icell)
           rhr(icell) = rr(icell)
           rhi(icell) = ri(icell)
        end if
     end do
!$omp end parallel do
  end do

  call cn_cdot(ilevel, br,bi, br,bi, zts)   ! <b,b> (real part = |b|^2)
  bnorm = sqrt(max(0.0d0, dble(zts)))
  if(bnorm == 0.0d0) then
     deallocate(br,bi,rr,ri,rhr,rhi,pr,pi,vr,vi,sr,si,trr,tii,xr,xi)
     return
  end if

  crho_old=(1.0d0,0.0d0); alp=(1.0d0,0.0d0); om=(1.0d0,0.0d0)

  do iter=1,max_iter
     call cn_cdot(ilevel, rhr,rhi, rr,ri, crho)
     if(abs(crho) == 0.0d0) exit                       ! breakdown
     bet = (crho/crho_old)*(alp/om)
     betr=dble(bet); beti=aimag(bet); omr=dble(om); omi=aimag(om)
     ! p = r + bet*(p - om*v)
     do ind=1,twotondim
!$omp parallel do private(i,igrid,icell,tr1,ti1) schedule(static)
        do i=1,active(ilevel)%ngrid
           igrid = active(ilevel)%igrid(i)
           icell = ICELL_OF(igrid,ind)
           if(son(icell) == 0) then
              tr1 = pr(icell) - (omr*vr(icell) - omi*vi(icell))
              ti1 = pi(icell) - (omr*vi(icell) + omi*vr(icell))
              pr(icell) = rr(icell) + (betr*tr1 - beti*ti1)
              pi(icell) = ri(icell) + (betr*ti1 + beti*tr1)
           end if
        end do
!$omp end parallel do
     end do
     call cn_matvec(ilevel, g, pr,pi, vr,vi, 0)        ! v = A p
     call cn_cdot(ilevel, rhr,rhi, vr,vi, zrv)
     alp = crho/zrv
     alr=dble(alp); ali=aimag(alp)
     ! s = r - alp*v
     do ind=1,twotondim
!$omp parallel do private(i,igrid,icell) schedule(static)
        do i=1,active(ilevel)%ngrid
           igrid = active(ilevel)%igrid(i)
           icell = ICELL_OF(igrid,ind)
           if(son(icell) == 0) then
              sr(icell) = rr(icell) - (alr*vr(icell) - ali*vi(icell))
              si(icell) = ri(icell) - (alr*vi(icell) + ali*vr(icell))
           end if
        end do
!$omp end parallel do
     end do
     call cn_cdot(ilevel, sr,si, sr,si, zts)
     rnorm = sqrt(max(0.0d0, dble(zts)))
     if(rnorm < cntol*bnorm) then
        ! x = x + alp*p ; converged on the half-step
        do ind=1,twotondim
!$omp parallel do private(i,igrid,icell) schedule(static)
           do i=1,active(ilevel)%ngrid
              igrid = active(ilevel)%igrid(i)
              icell = ICELL_OF(igrid,ind)
              if(son(icell) == 0) then
                 xr(icell) = xr(icell) + (alr*pr(icell) - ali*pi(icell))
                 xi(icell) = xi(icell) + (alr*pi(icell) + ali*pr(icell))
              end if
           end do
!$omp end parallel do
        end do
        exit
     end if
     call cn_matvec(ilevel, g, sr,si, trr,tii, 0)       ! t = A s
     ! One grid traversal and one collective for the two products needed by
     ! omega.  Keeping them separate doubled both memory traffic and global
     ! reduction latency in every full BiCGSTAB iteration.
     call cn_cdot2(ilevel, trr,tii, sr,si, trr,tii, zts,ztt) ! <t,s>, <t,t>
     if(abs(ztt) == 0.0d0) exit
     om = zts/ztt
     omr=dble(om); omi=aimag(om)
     ! x = x + alp*p + om*s ;  r = s - om*t
     do ind=1,twotondim
!$omp parallel do private(i,igrid,icell) schedule(static)
        do i=1,active(ilevel)%ngrid
           igrid = active(ilevel)%igrid(i)
           icell = ICELL_OF(igrid,ind)
           if(son(icell) == 0) then
              xr(icell) = xr(icell) + (alr*pr(icell) - ali*pi(icell)) &
                                    + (omr*sr(icell) - omi*si(icell))
              xi(icell) = xi(icell) + (alr*pi(icell) + ali*pr(icell)) &
                                    + (omr*si(icell) + omi*sr(icell))
              rr(icell) = sr(icell) - (omr*trr(icell) - omi*tii(icell))
              ri(icell) = si(icell) - (omr*tii(icell) + omi*trr(icell))
           end if
        end do
!$omp end parallel do
     end do
     call cn_cdot(ilevel, rr,ri, rr,ri, zts)
     rnorm = sqrt(max(0.0d0, dble(zts)))
     if(rnorm < cntol*bnorm) exit
     if(abs(om) == 0.0d0) exit
     crho_old = crho
  end do

  if((.not.memory_balance).and.lb_timing_interval>0)then
     if(mod(nstep_coarse,lb_timing_interval)==0) &
          lb_cn_iter_loc(ilevel)=lb_cn_iter_loc(ilevel)+ &
          int(min(iter,max_iter),kind=8)
  end if

  if(flux_audit) then
     audit_mass = 0.0d0
     audit_face = 0.0d0
     audit_volume = dx_loc**ndim
     ! Recompute the linear residual independently of the Krylov recurrence.
     call cn_matvec(ilevel, g, psi_re,psi_im, rr,ri, 0)
     call cn_matvec(ilevel, g, xr,xi, vr,vi, 0)
     do ind=1,twotondim
        do i=1,active(ilevel)%ngrid
           igrid = active(ilevel)%igrid(i)
           icell = ICELL_OF(igrid,ind)
           if(son(icell) /= 0) cycle
           rr(icell) = br(icell) - rr(icell) - vr(icell)
           ri(icell) = bi(icell) - ri(icell) - vi(icell)
           ! Difference of squares for the actual rounded state after commit.
           tr1 = psi_re(icell) + xr(icell)
           ti1 = psi_im(icell) + xi(icell)
           audit_mass(1) = audit_mass(1) + (tr1-psi_re(icell))*(tr1+psi_re(icell)) &
                + (ti1-psi_im(icell))*(ti1+psi_im(icell))
           audit_mass(7) = audit_mass(7) + (0.5d0*(tr1+psi_re(icell)))**2 &
                + (0.5d0*(ti1+psi_im(icell)))**2
        end do
     end do
     audit_mass(1) = audit_mass(1)*audit_volume
     call cn_cdot(ilevel, rr,ri, rr,ri, audit_dot)
     audit_residual = sqrt(max(0.0d0,dble(audit_dot)))/bnorm
  end if

  ! Commit: psi^{n+1} = psi^n + x   (leaf cells)
  do ind=1,twotondim
!$omp parallel do private(i,igrid,icell) schedule(static)
     do i=1,active(ilevel)%ngrid
        igrid = active(ilevel)%igrid(i)
        icell = ICELL_OF(igrid,ind)
        if(son(icell) == 0) then
           psi_re(icell) = psi_re(icell) + xr(icell)
           psi_im(icell) = psi_im(icell) + xi(icell)
        end if
     end do
!$omp end parallel do
  end do

  ! ================================================================
  ! Conservative boundary bookkeeping (hybrid): CN with Dirichlet
  ! ghosts exchanges mass through coarse-fine faces. The change of
  ! |psi_i|^2 due to a ghost face is EXACTLY (identity, no approx)
  !   drho_i = -(hbar*dt/dx^2) * Im(psibar_i^* psi_g)
  ! with psibar = (psi^n + psi^{n+1})/2 = psi^{n+1} - x/2.
  ! Credit -drho_i * (V_fine/V_parent) to the parent-level neighbour
  ! cell so total fluid+wave mass is machine-conserved.
  ! ================================================================
  if(fdm_use_hjm.and..not.fdm_hjm_cn_reflect_probe) then
     allocate(dmb(ntot)); dmb = 0.0d0
     cfac = hbar_code * dt_half / dx_loc**2
     vratio = 0.5d0**ndim
     do ind=1,twotondim
        igrid = headl(myid, ilevel)
        do while(igrid > 0)
           icell = ICELL_OF(igrid,ind)
           if(son(icell) == 0) then
              do idim=1,ndim
                 do inbor=1,2
                    call fdm_neighbor_cell(igrid, ilevel, ind, idim, inbor, icn)
                    if(icn == 0) then
                       call fdm_wave_ghost(igrid, ilevel, ind, idim, inbor, gre, gim, gfound)
                       if(gfound) then
                          psb_re = psi_re(icell) - 0.5d0*xr(icell)
                          psb_im = psi_im(icell) - 0.5d0*xi(icell)
                          drho_w = -cfac * (psb_re*gim - psb_im*gre)
                          ! Use the same defrag-safe topology for the ghost
                          ! interpolation and its conservative parent credit.
                          icpn = morton_nbor_cell(igrid, ilevel, &
                               2*(idim-1)+inbor)
                          if(icpn > 0) dmb(icpn) = dmb(icpn) - drho_w*vratio
                          if(flux_audit) then
                             flux_face = 2*(idim-1)+inbor
                             audit_face(flux_face,1) = audit_face(flux_face,1) + drho_w*audit_volume
                             audit_face(flux_face,2) = audit_face(flux_face,2) + abs(drho_w)*audit_volume
                             audit_face(flux_face,3) = audit_face(flux_face,3) + 1.0d0
                             if(icpn <= 0) then
                                audit_mass(5) = audit_mass(5) + 1.0d0
                             else if(cpu_map(icpn) /= myid) then
                                audit_mass(8) = audit_mass(8) + 1.0d0
                                audit_mass(9) = audit_mass(9) + abs(drho_w)*audit_volume
                             end if
                          end if
                       end if
                    end if
                 end do
              end do
           end if
           igrid = next(igrid)
        end do
     end do
     ! Reduce contributions accumulated on virtual parent cells to owners
     if(fdm_ghost2_rev) then
        call make_virtual_reverse_dp2(dmb(1), ilevel-1)
     else
        call make_virtual_reverse_dp(dmb(1), ilevel-1)
     end if
     ! Apply to local leaf cells at the parent level
     do ind=1,twotondim
        igrid = headl(myid, ilevel-1)
        do while(igrid > 0)
           icell = ICELL_OF(igrid,ind)
           if(flux_audit .and. son(icell) /= 0) &
                audit_mass(6) = audit_mass(6) + abs(dmb(icell))*audit_volume/vratio
           if(son(icell) == 0 .and. dmb(icell) /= 0.0d0) then
              if(flux_audit) then
                 audit_before = psi_re(icell)
                 if(allocated(fdm_parent_credit)) audit_before=fdm_parent_credit(icell)
                 if(ilevel-1 >= fdm_first_wave_level) audit_before = psi_re(icell)**2 + psi_im(icell)**2
              end if
              if(ilevel-1 < fdm_first_wave_level) then
                 ! Fluid parent: psi_re IS rho
                 if(allocated(fdm_parent_credit))then
                    fdm_parent_credit(icell)=fdm_parent_credit(icell)+dmb(icell)
                 else
                    psi_re(icell) = max(psi_re(icell) + dmb(icell), 1.0d-15)
                 end if
              else
                 ! Wave parent: rescale amplitude, keep phase
                 rho_old = psi_re(icell)**2 + psi_im(icell)**2
                 if(rho_old > 0.0d0) then
                    sfac = sqrt(max(0.0d0, (rho_old + dmb(icell))/rho_old))
                    psi_re(icell) = psi_re(icell)*sfac
                    psi_im(icell) = psi_im(icell)*sfac
                 end if
              end if
              if(flux_audit) then
                 audit_after = psi_re(icell)
                 if(allocated(fdm_parent_credit)) audit_after=fdm_parent_credit(icell)
                 if(ilevel-1 >= fdm_first_wave_level) audit_after = psi_re(icell)**2 + psi_im(icell)**2
                 audit_mass(2) = audit_mass(2) + dmb(icell)*audit_volume/vratio
                 audit_mass(3) = audit_mass(3) + (audit_after-audit_before)*audit_volume/vratio
                 audit_mass(4) = audit_mass(4) + abs(audit_after-audit_before-dmb(icell))*audit_volume/vratio
              end if
           end if
           igrid = next(igrid)
        end do
     end do
     if(fdm_ghost2) then
        call make_virtual_fine_dp2(psi_re(1), psi_im(1), ilevel-1)
     else
        call make_virtual_fine_dp(psi_re(1), ilevel-1)
        call make_virtual_fine_dp(psi_im(1), ilevel-1)
     end if
     if(flux_audit) then
        audit_local(1:9) = audit_mass
        audit_local(10:) = reshape(audit_face,[6*ndim])
#ifndef WITHOUTMPI
        call MPI_ALLREDUCE(audit_local,audit_global,size(audit_local),MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,flux_info)
#else
        audit_global = audit_local
#endif
        audit_bound = 2.0d0*sqrt(audit_global(7))*audit_residual*bnorm*audit_volume
        if(myid == 1) write(*,'(A,1X,2(I0,1X),*(ES25.16E3,1X))') &
             'RAR_FDM_FLUX_V1',nstep_coarse,ilevel,dt_half,audit_residual,audit_bound, &
             audit_global(1:6),audit_global(10:)
        if(myid == 1) write(*,'(A,1X,3(I0,1X),ES25.16E3)') 'RAR_FDM_REMOTE_CREDIT_V1', &
             nstep_coarse,ilevel,nint(audit_global(8)),audit_global(9)
     end if
     deallocate(dmb)
  else if(flux_audit.and.fdm_hjm_cn_reflect_probe) then
     audit_local(1:2) = [audit_mass(1),audit_mass(7)]
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(audit_local,audit_global,2,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,flux_info)
#else
     audit_global(1:2)=audit_local(1:2)
#endif
     audit_bound = 2.0d0*sqrt(audit_global(2))*audit_residual*bnorm*audit_volume
     if(myid==1)write(*,'(A,1X,2(I0,1X),4(ES25.16E3,1X))') &
          'RAR_FDM_REFLECT_DRIFT_V1',nstep_coarse,ilevel,dt_half,audit_residual,audit_global(1),audit_bound
  end if

  deallocate(br,bi,rr,ri,rhr,rhi,pr,pi,vr,vi,sr,si,trr,tii,xr,xi)

end subroutine fdm_drift_fd_cn
!################################################################
! Matrix-free apply of the CN operator on leaf cells at ilevel:
!   out = (1 + 6 i gg) in - i gg N[in]
! N[in] = sum of 6 same-level neighbours (Neumann/zero-gradient fallback:
! an absent neighbour contributes the centre value, matching the explicit
! and old Jacobi stencils). Ghosts of `in` are synced first so inter-rank
! leaf neighbours couple exactly. `in` must be 0 on non-leaf/boundary cells
! (correction vectors satisfy this; for the b/Apsi calls `in`=psi is the
! intended Dirichlet boundary data).
!################################################################
subroutine cn_matvec(ilevel, gg, inr, ini, outr, outi, bmode)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel
  real(dp),intent(in)::gg
  real(dp),dimension(*)::inr,ini
  real(dp),dimension(*)::outr,outi
  ! bmode: closure at coarse-fine faces (missing same-level neighbour).
  !   Hybrid (fdm_use_hjm):
  !     0 = correction vector: Dirichlet, contributes 0
  !     1 = b-build from psi^n: contributes 2*ghost (psi_g^n + psi_g^{n+1})
  !         with the ghost interpolated/converted from the fluid parent
  !   All-wave or reflecting HJM probe: Neumann (centre value)
  integer,intent(in)::bmode
  integer::igrid,ind,icell,idim,inbor,icn,i
  real(dp)::nr,ni,gre,gim
  logical::gfound

  if((.not.memory_balance).and.lb_timing_interval>0)then
     if(mod(nstep_coarse,lb_timing_interval)==0) &
          lb_cn_matvec_loc(ilevel)=lb_cn_matvec_loc(ilevel)+1_8
  end if

  if(fdm_ghost2) then
     if(timer_report_interval>0) call timer('fdm-cn-ghost','start')
     call make_virtual_fine_dp2(inr(1), ini(1), ilevel)
  else
     if(timer_report_interval>0) call timer('fdm-cn-ghost','start')
     call make_virtual_fine_dp(inr(1), ilevel)
     call make_virtual_fine_dp(ini(1), ilevel)
  end if
  if(timer_report_interval>0) call timer('fdm-drift-fd','start')

  do ind=1,twotondim
!$omp parallel do private(i,igrid,icell,idim,inbor,icn,nr,ni,gre,gim,gfound) schedule(static)
     do i=1,active(ilevel)%ngrid
        igrid = active(ilevel)%igrid(i)
        icell = ICELL_OF(igrid,ind)
        if(son(icell) == 0) then
           nr = 0.0d0; ni = 0.0d0
           do idim=1,ndim
              do inbor=1,2
                 call fdm_neighbor_cell(igrid, ilevel, ind, idim, inbor, icn)
                 if(icn > 0) then
                    nr = nr + inr(icn); ni = ni + ini(icn)
                 else if(fdm_use_hjm.and..not.fdm_hjm_cn_reflect_probe) then
                    if(bmode == 1) then
                       call fdm_wave_ghost(igrid, ilevel, ind, idim, inbor, gre, gim, gfound)
                       if(gfound) then
                          nr = nr + 2.0d0*gre; ni = ni + 2.0d0*gim
                       else
                          nr = nr + inr(icell); ni = ni + ini(icell)
                       end if
                    end if
                    ! bmode==0: Dirichlet — missing link contributes nothing
                 else
                    nr = nr + inr(icell); ni = ni + ini(icell)
                 end if
              end do
           end do
           ! (1+6i gg)(inr+i ini) - i gg (nr + i ni)
           outr(icell) = inr(icell) - 6.0d0*gg*ini(icell) + gg*ni
           outi(icell) = ini(icell) + 6.0d0*gg*inr(icell) - gg*nr
        end if
     end do
!$omp end parallel do
  end do

end subroutine cn_matvec
!################################################################
! Complex inner product <a,b> = sum_leaf conj(a)*b over ilevel leaf cells,
! reduced across ranks. Returns a complex(dp) scalar.
!################################################################
subroutine cn_cdot(ilevel, ar, ai, br, bi, res)
  use amr_commons
  use poisson_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer,intent(in)::ilevel
  real(dp),dimension(*)::ar,ai,br,bi
  complex(dp),intent(out)::res
  integer::igrid,ind,icell,info,i
  real(dp)::loc(2),glob(2),s1,s2

  if(timer_report_interval>0) call timer('fdm-cn-dot','start')
  s1=0.0d0; s2=0.0d0
  do ind=1,twotondim
!$omp parallel do private(i,igrid,icell) reduction(+:s1,s2) schedule(static)
     do i=1,active(ilevel)%ngrid
        igrid = active(ilevel)%igrid(i)
        icell = ICELL_OF(igrid,ind)
        if(son(icell) == 0) then
           s1 = s1 + ar(icell)*br(icell) + ai(icell)*bi(icell)
           s2 = s2 + ar(icell)*bi(icell) - ai(icell)*br(icell)
        end if
     end do
!$omp end parallel do
  end do
  loc(1)=s1; loc(2)=s2
  glob = loc
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(loc, glob, 2, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
#endif
  res = cmplx(glob(1), glob(2), kind=dp)
  if(timer_report_interval>0) call timer('fdm-drift-fd','start')

end subroutine cn_cdot
!################################################################
! Two complex inner products sharing the same left vector.  This is used for
! <t,s> and <t,t> in BiCGSTAB so both reductions travel in one MPI collective.
! Each accumulator retains the same cell order as cn_cdot.
!################################################################
subroutine cn_cdot2(ilevel, ar, ai, br, bi, cr, ci, res_ab, res_ac)
  use amr_commons
  use poisson_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer,intent(in)::ilevel
  real(dp),dimension(*)::ar,ai,br,bi,cr,ci
  complex(dp),intent(out)::res_ab,res_ac
  integer::igrid,ind,icell,info,i
  real(dp)::loc(4),glob(4),sabr,sabi,sacr,saci

  if(timer_report_interval>0) call timer('fdm-cn-dot','start')
  sabr=0.0d0; sabi=0.0d0; sacr=0.0d0; saci=0.0d0
  do ind=1,twotondim
!$omp parallel do private(i,igrid,icell) reduction(+:sabr,sabi,sacr,saci) schedule(static)
     do i=1,active(ilevel)%ngrid
        igrid = active(ilevel)%igrid(i)
        icell = ICELL_OF(igrid,ind)
        if(son(icell) == 0) then
           sabr = sabr + ar(icell)*br(icell) + ai(icell)*bi(icell)
           sabi = sabi + ar(icell)*bi(icell) - ai(icell)*br(icell)
           sacr = sacr + ar(icell)*cr(icell) + ai(icell)*ci(icell)
           saci = saci + ar(icell)*ci(icell) - ai(icell)*cr(icell)
        end if
     end do
!$omp end parallel do
  end do
  loc(1)=sabr; loc(2)=sabi; loc(3)=sacr; loc(4)=saci
  glob = loc
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(loc, glob, 4, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
#endif
  res_ab = cmplx(glob(1), glob(2), kind=dp)
  res_ac = cmplx(glob(3), glob(4), kind=dp)
  if(timer_report_interval>0) call timer('fdm-drift-fd','start')

end subroutine cn_cdot2
!################################################################
! Clear a completed timing window and begin the next one without inheriting
! finalize_timer/reset_timer's loop-mutated global timer index.  Keeping this
! helper in the FDM patch avoids changing the shared cuRamses timer backend.
!################################################################
subroutine fdm_reset_timer_running(label)
  use timer_m, only: timer_time=>time,ntimer,itimer
  implicit none
  character(len=*),intent(in)::label
  integer::i

  do i=1,ntimer
     timer_time(i)=0.0d0
  end do
  itimer=0
  call timer(label,'start')

end subroutine fdm_reset_timer_running
!################################################################
! Copy scratch (new_re,new_im) back into psi_re,psi_im for leaf cells.
!################################################################
subroutine cn_copy_to_psi(ilevel, src_re, src_im)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel
  real(dp),dimension(:),intent(in)::src_re,src_im
  integer::igrid,ind,icell
  do ind=1,twotondim
     igrid = headl(myid, ilevel)
     do while(igrid > 0)
        icell = ICELL_OF(igrid,ind)
        if(son(icell) == 0) then
           psi_re(icell) = src_re(icell)
           psi_im(icell) = src_im(icell)
        end if
        igrid = next(igrid)
     end do
  end do
end subroutine cn_copy_to_psi
!################################################################
! Maximum squared de Broglie wavenumber |grad theta|^2 over leaf cells at
! ilevel, used by the Madelung/hybrid timestep (fdm_hybrid). theta is the
! wavefunction phase; grad theta is the Madelung velocity field (up to hbar/a):
!   d(theta)/dx_i = Im(conj(psi) d psi/dx_i)/|psi|^2
!                 = (psi_re*d psi_im - psi_im*d psi_re)/(|psi|^2)
! Computed branch-cut-free from central differences of psi (no atan2). A
! density floor guards near-empty cells. Result is a global MPI max so the
! timestep is set by the highest-k (most quantum) cell anywhere on the level.
!################################################################
subroutine fdm_kdb_max_level(ilevel, k2max)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer,intent(in)::ilevel
  real(dp),intent(out)::k2max

  integer::igrid,ind,i,icell,idim,icp,icm,nx_loc,info
  real(dp)::dx,scale,dx_loc,inv2dx,rho2,rho_floor
  real(dp)::dre,dim,dth,k2,k2loc,k2glob

  dx = 0.5d0**ilevel
  nx_loc = icoarse_max - icoarse_min + 1
  scale = boxlen / dble(nx_loc)
  dx_loc = dx * scale
  inv2dx = 0.5d0 / dx_loc
  rho_floor = 1.0d-6            ! mean |psi|^2 = 1; ignore near-empty cells

  call make_virtual_fine_dp(psi_re(1), ilevel)
  call make_virtual_fine_dp(psi_im(1), ilevel)

  k2loc = 0.0d0
!$omp parallel do collapse(2) &
!$omp& private(igrid,icell,rho2,k2,idim,icp,icm,dre,dim,dth) &
!$omp& reduction(max:k2loc) schedule(static)
  do ind=1,twotondim
     do i=1,active(ilevel)%ngrid
        igrid = active(ilevel)%igrid(i)
        icell = ICELL_OF(igrid,ind)
        if(son(icell) == 0) then
           rho2 = psi_re(icell)**2 + psi_im(icell)**2
           if(rho2 > rho_floor) then
              k2 = 0.0d0
              do idim=1,ndim
                 call fdm_neighbor_cell(igrid, ilevel, ind, idim, 2, icp)
                 call fdm_neighbor_cell(igrid, ilevel, ind, idim, 1, icm)
                 if(icp > 0 .and. icm > 0) then
                    dre = (psi_re(icp) - psi_re(icm)) * inv2dx
                    dim = (psi_im(icp) - psi_im(icm)) * inv2dx
                    ! d(theta)/dx_i
                    dth = (psi_re(icell)*dim - psi_im(icell)*dre) / rho2
                    k2 = k2 + dth*dth
                 end if
              end do
              if(k2 > k2loc) k2loc = k2
           end if
        end if
     end do
  end do
!$omp end parallel do

  k2glob = k2loc
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(k2loc, k2glob, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, info)
#endif
  k2max = k2glob

end subroutine fdm_kdb_max_level
!################################################################
! Compute max Madelung phase gradient |nabla theta| at a level.
! Phase gradient = Im(psi* nabla psi)/|psi|^2 — isolates velocity
! from amplitude gradient noise.
! Every fluid leaf enters the CFL maximum.  A C1-large leaf may be flagged for
! refinement, but it is still advanced by HJM in the current step; excluding
! it can violate the multidimensional upwind positivity bound.  Refined
! neighbours remain mirrored so a stale restricted phase across the seam does
! not manufacture a velocity.
!################################################################
subroutine fdm_vmax_level(ilevel, dtheta_max)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer,intent(in)::ilevel
  real(dp),intent(out)::dtheta_max

  integer::igrid,ind,i,icell,idim,icp,icm,nx_loc,info
  real(dp)::dx,scale,dx_loc,inv2dx,rho2,sqrho_c,sqrho_L,sqrho_R
  real(dp)::dre,dim,dth,dth2,dth2_loc,dth2_glob
  real(dp)::c1_dim,c1_cell
  real(dp)::S_L,S_R,re_L,re_R,im_L,im_R
  logical::is_fluid,ok_p,ok_m
  integer::n_total,n_leaf,n_lowrho,n_c1high,n_valid
  integer::n_total_g,n_leaf_g,n_lowrho_g,n_c1high_g,n_valid_g
  integer,parameter::NBINS_C1=8
  real(dp),parameter::c1_edges(NBINS_C1+1) = &
       (/0.0d0, 0.01d0, 0.03d0, 0.1d0, 0.3d0, 1.0d0, 3.0d0, 10.0d0, 1.0d30/)
  integer::c1_hist(NBINS_C1), c1_hist_g(NBINS_C1), ibin
  integer::c1_hist_thr(NBINS_C1)
  integer::n_total_thr,n_leaf_thr,n_lowrho_thr,n_c1high_thr,n_valid_thr
  real(dp)::c1_max_loc, c1_max_glob
  real(dp)::dth_max_loc, dth_at_c1max
  real(dp)::c1_max_thr,dth_at_c1max_thr,dth2_max_thr,c1_at_dthmax_thr

  n_total=0; n_leaf=0; n_lowrho=0; n_c1high=0; n_valid=0
  c1_hist = 0; c1_max_loc = 0.0d0
  dth_max_loc = 0.0d0; dth_at_c1max = 0.0d0
  dx = 0.5d0**ilevel
  nx_loc = icoarse_max - icoarse_min + 1
  scale = boxlen / dble(nx_loc)
  dx_loc = dx * scale
  inv2dx = 0.5d0 / dx_loc
  is_fluid = (fdm_use_hjm .and. ilevel < fdm_first_wave_level)

  call make_virtual_fine_dp(psi_re(1), ilevel)
  call make_virtual_fine_dp(psi_im(1), ilevel)

  dth2_loc = 0.0d0
!$omp parallel default(shared) &
!$omp& private(ind,i,igrid,icell,idim,icp,icm,rho2,sqrho_c,sqrho_L,sqrho_R, &
!$omp& dre,dim,dth,dth2,c1_dim,c1_cell,S_L,S_R,re_L,re_R,im_L,im_R, &
!$omp& ok_p,ok_m,ibin,c1_hist_thr,n_total_thr,n_leaf_thr,n_lowrho_thr, &
!$omp& n_c1high_thr,n_valid_thr,c1_max_thr,dth_at_c1max_thr, &
!$omp& dth2_max_thr,c1_at_dthmax_thr)
  n_total_thr=0; n_leaf_thr=0; n_lowrho_thr=0
  n_c1high_thr=0; n_valid_thr=0; c1_hist_thr=0
  c1_max_thr=0.0d0; dth_at_c1max_thr=0.0d0
  dth2_max_thr=0.0d0; c1_at_dthmax_thr=0.0d0
!$omp do collapse(2) schedule(static)
  do ind=1,twotondim
     do i=1,active(ilevel)%ngrid
        igrid = active(ilevel)%igrid(i)
        icell = ICELL_OF(igrid,ind)
        n_total_thr = n_total_thr + 1
        if(son(icell) == 0) then
           n_leaf_thr = n_leaf_thr + 1
           if(is_fluid) then
              rho2 = max(psi_re(icell),0.0d0)   ! psi_re = rho on fluid levels
           else
              rho2 = psi_re(icell)**2 + psi_im(icell)**2
           end if
           sqrho_c = sqrt(rho2)
           if(sqrho_c > 1.0d-8) then
              c1_cell = 0.0d0
              dth2 = 0.0d0
              do idim=1,ndim
                 call fdm_neighbor_cell(igrid, ilevel, ind, idim, 2, icp)
                 call fdm_neighbor_cell(igrid, ilevel, ind, idim, 1, icm)
                 ! A refined neighbour is not a co-level cell. Its stored value
                 ! is whatever the restriction left there, and on a fluid level
                 ! that S was rebased onto the parent's own earlier value, which
                 ! keeps it continuous in time but not with the neighbouring
                 ! leaf's HJM action. Differencing across that seam manufactures
                 ! a huge grad(S), which collapses dt_adv through dtheta_max.
                 ! Mirror the centre instead, exactly as the HJM solver does.
                 ok_p = .false.; ok_m = .false.
                 if(icp > 0) ok_p = (son(icp) == 0)
                 if(icm > 0) ok_m = (son(icm) == 0)
                 if(ok_p .or. ok_m) then
                    if(is_fluid) then
                       sqrho_R = sqrho_c; sqrho_L = sqrho_c
                       S_R = psi_im(icell); S_L = psi_im(icell)
                       if(ok_p)then
                          sqrho_R = sqrt(max(psi_re(icp),0.0d0)); S_R = psi_im(icp)
                       end if
                       if(ok_m)then
                          sqrho_L = sqrt(max(psi_re(icm),0.0d0)); S_L = psi_im(icm)
                       end if
                       c1_dim = abs(sqrho_R - 2.0d0*sqrho_c + sqrho_L) / sqrho_c
                       c1_cell = max(c1_cell, c1_dim)
                       ! dtheta = grad(S)/hbar (S unwrapped)
                       dth = (S_R - S_L) * inv2dx / hbar_code
                       dth2 = dth2 + dth*dth
                    else
                       re_R = psi_re(icell); im_R = psi_im(icell)
                       re_L = psi_re(icell); im_L = psi_im(icell)
                       if(ok_p)then
                          re_R = psi_re(icp); im_R = psi_im(icp)
                       end if
                       if(ok_m)then
                          re_L = psi_re(icm); im_L = psi_im(icm)
                       end if
                       sqrho_R = sqrt(re_R**2 + im_R**2)
                       sqrho_L = sqrt(re_L**2 + im_L**2)
                       c1_dim = abs(sqrho_R - 2.0d0*sqrho_c + sqrho_L) / sqrho_c
                       c1_cell = max(c1_cell, c1_dim)
                       dre = (re_R - re_L) * inv2dx
                       dim = (im_R - im_L) * inv2dx
                       dth = (psi_re(icell)*dim - psi_im(icell)*dre) / rho2
                       dth2 = dth2 + dth*dth
                    end if
                 end if
              end do
              do ibin=1,NBINS_C1
                 if(c1_cell < c1_edges(ibin+1)) then
                    c1_hist_thr(ibin) = c1_hist_thr(ibin) + 1
                    exit
                 end if
              end do
              if(c1_cell > c1_max_thr) then
                 c1_max_thr = c1_cell
                 dth_at_c1max_thr = sqrt(dth2)
              end if
              if(c1_cell < fdm_hjm_C1) then
                 n_valid_thr = n_valid_thr + 1
              else
                 n_c1high_thr = n_c1high_thr + 1
              end if
              if(dth2 > dth2_max_thr) then
                 dth2_max_thr = dth2
                 c1_at_dthmax_thr = c1_cell
              end if
           else
              n_lowrho_thr = n_lowrho_thr + 1
           end if
        end if
     end do
  end do
!$omp end do
!$omp critical(fdm_vmax_merge)
  n_total = n_total + n_total_thr
  n_leaf = n_leaf + n_leaf_thr
  n_lowrho = n_lowrho + n_lowrho_thr
  n_c1high = n_c1high + n_c1high_thr
  n_valid = n_valid + n_valid_thr
  c1_hist = c1_hist + c1_hist_thr
  if(c1_max_thr > c1_max_loc) then
     c1_max_loc = c1_max_thr
     dth_at_c1max = dth_at_c1max_thr
  end if
  if(dth2_max_thr > dth2_loc) then
     dth2_loc = dth2_max_thr
     dth_max_loc = c1_at_dthmax_thr
  end if
!$omp end critical(fdm_vmax_merge)
!$omp end parallel

  n_total_g=n_total; n_leaf_g=n_leaf; n_lowrho_g=n_lowrho
  n_c1high_g=n_c1high; n_valid_g=n_valid
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(n_total,  n_total_g,  1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, info)
  call MPI_ALLREDUCE(n_leaf,   n_leaf_g,   1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, info)
  call MPI_ALLREDUCE(n_lowrho, n_lowrho_g, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, info)
  call MPI_ALLREDUCE(n_c1high, n_c1high_g, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, info)
  call MPI_ALLREDUCE(n_valid,  n_valid_g,  1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, info)
#endif
  c1_hist_g = c1_hist
  c1_max_glob = c1_max_loc
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(c1_hist, c1_hist_g, NBINS_C1, MPI_INTEGER, &
       MPI_SUM, MPI_COMM_WORLD, info)
  call MPI_ALLREDUCE(c1_max_loc, c1_max_glob, 1, MPI_DOUBLE_PRECISION, &
       MPI_MAX, MPI_COMM_WORLD, info)
#endif
  if(myid==1 .and. nstep_coarse_old < 60) then
     write(*,'(" VMAX_DBG: total=",I12," leaf=",I12," lowrho=",I12,&
          &" c1high=",I12," c1low=",I12)') &
          n_total_g, n_leaf_g, n_lowrho_g, n_c1high_g, n_valid_g
     write(*,'(" C1_HIST: <0.01=",I10," <0.03=",I10," <0.1=",I10,&
          &" <0.3=",I10)') c1_hist_g(1),c1_hist_g(2),c1_hist_g(3),c1_hist_g(4)
     write(*,'("          <1.0=",I10," <3.0=",I10," <10=",I10,&
          &" >=10=",I10)') c1_hist_g(5),c1_hist_g(6),c1_hist_g(7),c1_hist_g(8)
     write(*,'(" C1_MAX=",1PE10.3," dth_at_c1max=",1PE10.3,&
          &" dth_max_c1=",1PE10.3)') c1_max_glob, dth_at_c1max, dth_max_loc
  end if

  dth2_glob = dth2_loc
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(dth2_loc, dth2_glob, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, info)
#endif
  dtheta_max = sqrt(dth2_glob)

end subroutine fdm_vmax_level
!################################################################
! Compute max Madelung C1 = |sqrt(rho)_R - 2 sqrt(rho)_C + sqrt(rho)_L| / sqrt(rho)_C
! across all leaf cells at a level (for C1-adaptive quantum CFL).
!################################################################
subroutine fdm_c1max_level(ilevel, c1max)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer,intent(in)::ilevel
  real(dp),intent(out)::c1max

  integer::igrid,ind,icell,idim,icp,icm,info
  real(dp)::sqrho_c,sqrho_L,sqrho_R,c1_dim,c1_cell
  real(dp)::c1_loc,c1_glob

  call make_virtual_fine_dp(psi_re(1), ilevel)
  call make_virtual_fine_dp(psi_im(1), ilevel)

  c1_loc = 0.0d0
  do ind=1,twotondim
     igrid = headl(myid, ilevel)
     do while(igrid > 0)
        icell = ICELL_OF(igrid,ind)
        if(son(icell) == 0) then
           sqrho_c = sqrt(psi_re(icell)**2 + psi_im(icell)**2)
           if(sqrho_c > 1.0d-8) then
              c1_cell = 0.0d0
              do idim=1,ndim
                 call fdm_neighbor_cell(igrid, ilevel, ind, idim, 1, icm)
                 call fdm_neighbor_cell(igrid, ilevel, ind, idim, 2, icp)
                 if(icm > 0 .and. icp > 0) then
                    sqrho_L = sqrt(psi_re(icm)**2 + psi_im(icm)**2)
                    sqrho_R = sqrt(psi_re(icp)**2 + psi_im(icp)**2)
                    c1_dim = abs(sqrho_R - 2.0d0*sqrho_c + sqrho_L) / sqrho_c
                    c1_cell = max(c1_cell, c1_dim)
                 end if
              end do
              if(c1_cell > c1_loc) c1_loc = c1_cell
           end if
        end if
        igrid = next(igrid)
     end do
  end do

  c1_glob = c1_loc
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(c1_loc, c1_glob, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, info)
#endif
  c1max = c1_glob

end subroutine fdm_c1max_level
!################################################################
! Explicit FD kinetic step (with automatic sub-cycling for stability)
!################################################################
subroutine fdm_drift_fd_explicit(ilevel, dt_half)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel
  real(dp),intent(in)::dt_half

  integer::igrid,ind,icell,isub,nsub
  real(dp)::dx,scale,dx_loc,alpha,alpha_sub,dt_sub
  real(dp)::lap_re,lap_im,psi_re_c,psi_im_c
  real(dp)::gre,gim
  logical::gfound
  integer::nx_loc,idim,inbor,icell_nbor

  dx = 0.5d0**ilevel
  nx_loc = icoarse_max - icoarse_min + 1
  scale = boxlen / dble(nx_loc)
  dx_loc = dx * scale

  ! Full alpha for the requested dt_half
  alpha = hbar_code * dt_half / (2.0d0 * dx_loc**2)

  ! Sub-cycle if alpha > 1/6 (CFL limit)
  nsub = max(1, int(6.0d0*alpha) + 1)
  dt_sub = dt_half / dble(nsub)
  alpha_sub = alpha / dble(nsub)

  do isub=1,nsub
     ! Ghost zone exchange at start of each sub-step
     call make_virtual_fine_dp(psi_re(1), ilevel)
     call make_virtual_fine_dp(psi_im(1), ilevel)

     do ind=1,twotondim
        igrid = headl(myid, ilevel)
        do while(igrid > 0)
           icell = ICELL_OF(igrid,ind)
           if(son(icell) == 0) then
              psi_re_c = psi_re(icell)
              psi_im_c = psi_im(icell)

              ! 7-point Laplacian
              lap_re = -6.0d0 * psi_re_c
              lap_im = -6.0d0 * psi_im_c
              do idim=1,ndim
                 do inbor=1,2
                    call fdm_neighbor_cell(igrid, ilevel, ind, idim, inbor, icell_nbor)
                    if(icell_nbor > 0) then
                       lap_re = lap_re + psi_re(icell_nbor)
                       lap_im = lap_im + psi_im(icell_nbor)
                    else if(fdm_use_hjm) then
                       ! Dirichlet ghost from the (fluid) parent level.
                       ! NOTE: no conservative bookkeeping here (only the CN
                       ! path has it) — use fdm_kinetic=1 for hybrid runs.
                       call fdm_wave_ghost(igrid, ilevel, ind, idim, inbor, gre, gim, gfound)
                       if(gfound) then
                          lap_re = lap_re + gre
                          lap_im = lap_im + gim
                       else
                          lap_re = lap_re + psi_re_c
                          lap_im = lap_im + psi_im_c
                       end if
                    else
                       lap_re = lap_re + psi_re_c
                       lap_im = lap_im + psi_im_c
                    end if
                 end do
              end do

              ! Explicit update: dpsi = i*(hbar/2a^2)*L*dt
              psi_re(icell) = psi_re_c - alpha_sub * lap_im
              psi_im(icell) = psi_im_c + alpha_sub * lap_re
           end if
           igrid = next(igrid)
        end do
     end do
  end do

end subroutine fdm_drift_fd_explicit
!################################################################
! Find the neighbor cell of subcell ind in grid igrid
! in direction (idim, inbor): idim=1,2,3; inbor=1(left),2(right)
!################################################################
subroutine fdm_neighbor_cell(igrid, ilevel, ind, idim, inbor, icell_nbor)
  use amr_commons
  use morton_hash
#include "amr_index.h"
  implicit none
  integer,intent(in)::igrid, ilevel, ind, idim, inbor
  integer,intent(out)::icell_nbor

  integer::ind_bit, ind_nbor, igrid_nbor

  ind_bit = iand(ishft(ind-1, -(idim-1)), 1)  ! 0 or 1

  if(inbor == 2) then
     ! Right neighbor
     if(ind_bit == 0) then
        ! Neighbor is in same grid, flip this dimension bit
        ind_nbor = ind + ishft(1, idim-1)
        icell_nbor = ICELL_OF(igrid,ind_nbor)
     else
        ! Neighbor is in adjacent grid (Morton lookup, defrag-safe)
        igrid_nbor = morton_nbor_grid(igrid, ilevel, 2*idim)
        if(igrid_nbor == 0) then
           icell_nbor = 0; return
        end if
        ind_nbor = ind - ishft(1, idim-1)
        icell_nbor = ICELL_OF(igrid_nbor,ind_nbor)
     end if
  else
     ! Left neighbor
     if(ind_bit == 1) then
        ! Neighbor is in same grid
        ind_nbor = ind - ishft(1, idim-1)
        icell_nbor = ICELL_OF(igrid,ind_nbor)
     else
        ! Neighbor is in adjacent grid (Morton lookup, defrag-safe)
        igrid_nbor = morton_nbor_grid(igrid, ilevel, 2*idim-1)
        if(igrid_nbor == 0) then
           icell_nbor = 0; return
        end if
        ind_nbor = ind + ishft(1, idim-1)
        icell_nbor = ICELL_OF(igrid_nbor,ind_nbor)
     end if
  end if

end subroutine fdm_neighbor_cell
!################################################################
! Dirichlet ghost value for a wave-level cell whose same-level
! neighbour is missing (coarse-fine boundary, hybrid runs).
! Interpolates the father-level field to the ghost fine-cell
! position along the face normal (w=0.25 toward our own father)
! and converts fluid (rho,S) -> psi when the parent is a fluid
! level. The fluid HJ equation evolves the SAME action S as the
! Schrodinger phase (up to QP), so the converted phase stays
! coherent with the wave patch interior.
! found=.false. -> caller falls back to the legacy closure.
!################################################################
subroutine fdm_wave_ghost(igrid, ilevel, ind, idim, inbor, gre, gim, found)
  use amr_commons
  use poisson_commons
  use fdm_commons
  use morton_hash, only: morton_nbor_cell
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  integer,intent(in)::igrid, ilevel, ind, idim, inbor
  real(dp),intent(out)::gre, gim
  logical,intent(out)::found

  integer::icell_pf, icell_pn, axis, pgrid, pchild, left, right
  real(dp)::rho_g, S_g, amp, theta, rho_neighbor, action_neighbor
  real(dp)::side, minus(2), plus(2), centre(2),dx_coarse,dx_fine
  real(dp)::period(3),origin(3),ghost_position(3),affine(3)
  real(dp),parameter::w = 0.25d0

  found = .false.
  gre = 0.0d0; gim = 0.0d0

  icell_pf = father(igrid)
  ! Keep the interpolation and compensating credit on the identical,
  ! defrag-safe parent cell after load-balance remapping.
  icell_pn = morton_nbor_cell(igrid, ilevel, 2*(idim-1)+inbor)
  if(icell_pf <= 0 .or. icell_pn <= 0) return

  if(fdm_use_hjm .and. ilevel-1 < fdm_first_wave_level) then
     ! Parent holds (rho, S): interpolate, then convert to psi
     rho_neighbor=psi_re(icell_pn)
     action_neighbor=psi_im(icell_pn)
     if(allocated(fdm_parent_credit).and.son(icell_pn)==0)then
        rho_neighbor=rho_neighbor+fdm_predictor_fraction*(fdm_parent_rho_pred(icell_pn)-rho_neighbor)
        action_neighbor=action_neighbor+fdm_predictor_fraction*(fdm_parent_action_pred(icell_pn)-action_neighbor)
     end if
     rho_g = (1.0d0-w)*rho_neighbor + w*psi_re(icell_pf)
     S_g   = (1.0d0-w)*action_neighbor + w*psi_im(icell_pf)
     if(fdm_hjm_transverse_ghost)then
        if(.not.allocated(fdm_parent_credit).or.son(icell_pn)/=0)return
        pgrid=IGRID_OF(icell_pn)
        pchild=ICHILD_OF(icell_pn)
        centre=[rho_neighbor,action_neighbor]
        dx_fine=0.5d0**ilevel
        dx_coarse=2.0d0*dx_fine
        period=dble([nx,ny,nz])
        origin=cell_centre(icell_pn,dx_coarse)
        affine=w*periodic_offset(cell_centre(icell_pf,dx_coarse))
        ghost_position=cell_centre(ICELL_OF(igrid,ind),dx_fine)
        ghost_position(idim)=ghost_position(idim)+dble(2*inbor-3)*dx_fine
        do axis=1,ndim
           if(axis==idim)cycle
           call fdm_neighbor_cell(pgrid,ilevel-1,pchild,axis,1,left)
           call fdm_neighbor_cell(pgrid,ilevel-1,pchild,axis,2,right)
           if(min(left,right)<=0)return
           if(son(left)/=0.or.son(right)/=0)return
           minus=midpoint_state(left)
           plus=midpoint_state(right)
           if(.not.all(ieee_is_finite([minus,centre,plus])).or.min(minus(1),centre(1),plus(1))<=0.0d0)return
           ! The fluid action is unwrapped. Reject under-resolved jumps in this smooth-field test.
           if(max(abs(minus(2)-centre(2)),abs(plus(2)-centre(2)))>acos(-1.0d0)*hbar_code)return
           side=2.0d0*dble(ibits(ind-1,axis-1,1))-1.0d0
           affine=affine+0.125d0*side*(periodic_offset(cell_centre(right,dx_coarse))- &
                periodic_offset(cell_centre(left,dx_coarse)))
           rho_g=rho_g+0.125d0*side*(plus(1)-minus(1))
           S_g=S_g+0.125d0*side*(plus(2)-minus(2))
        end do
        ! The same stencil applied to an affine coordinate field must reach
        ! the physical fine ghost centre in all three directions.
        if(any(abs(affine-periodic_offset(ghost_position))>1.0d-10*dx_coarse))return
        if(.not.all(ieee_is_finite([rho_g,S_g])).or.rho_g<=0.0d0)return
     end if
     amp = sqrt(max(rho_g, 0.0d0))
     theta = S_g / hbar_code
     gre = amp*cos(theta)
     gim = amp*sin(theta)
  else
     ! Parent holds psi: interpolate (Re, Im) directly
     gre = (1.0d0-w)*psi_re(icell_pn) + w*psi_re(icell_pf)
     gim = (1.0d0-w)*psi_im(icell_pn) + w*psi_im(icell_pf)
  end if
  found = .true.

contains

  function cell_centre(cell,dx) result(position)
    integer,intent(in)::cell
    real(dp),intent(in)::dx
    real(dp)::position(3)
    integer::bits,axis

    bits=ICHILD_OF(cell)-1
    position=xg(IGRID_OF(cell),1:3)
    do axis=1,3
       position(axis)=position(axis)+(dble(ibits(bits,axis-1,1))-0.5d0)*dx
    end do
  end function cell_centre

  function periodic_offset(position) result(delta)
    real(dp),intent(in)::position(3)
    real(dp)::delta(3)

    delta=position-origin
    delta=delta-period*anint(delta/period)
  end function periodic_offset

  function midpoint_state(cell) result(state)
    integer,intent(in)::cell
    real(dp)::state(2)

    state=[psi_re(cell),psi_im(cell)]
    state=state+fdm_predictor_fraction*([fdm_parent_rho_pred(cell),fdm_parent_action_pred(cell)]-state)
  end function midpoint_state

end subroutine fdm_wave_ghost
! Check all stencils collectively before the threaded CN operator reads them.
subroutine fdm_validate_transverse_ghosts(ilevel)
  use amr_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer,intent(in)::ilevel
  integer::i,igrid,ind,cell,axis,side,neighbor,face,info
  integer::local(2*ndim+1),global(2*ndim+1)
  real(dp)::re,im
  logical::valid

  local=0
  do i=1,active(ilevel)%ngrid
     igrid=active(ilevel)%igrid(i)
     do ind=1,twotondim
        cell=ICELL_OF(igrid,ind)
        if(son(cell)/=0)cycle
        do axis=1,ndim
           do side=1,2
              call fdm_neighbor_cell(igrid,ilevel,ind,axis,side,neighbor)
              if(neighbor/=0)cycle
              face=2*(axis-1)+side
              call fdm_wave_ghost(igrid,ilevel,ind,axis,side,re,im,valid)
              if(valid)then
                 local(face)=local(face)+1
              else
                 local(2*ndim+1)=local(2*ndim+1)+1
              end if
           end do
        end do
     end do
  end do
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(local,global,size(local),MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#else
  global=local
#endif
  if(global(2*ndim+1)/=0.or.sum(global(1:2*ndim))==0)then
     if(myid==1)write(*,*)'ERROR: unsupported HJM transverse ghost samples',global
     call clean_stop
  end if
  if(myid==1)write(*,'(A,1X,8(I0,1X))') 'RAR_FDM_TRANSVERSE_GHOST_V1',nstep_coarse,ilevel,global(1:2*ndim)
end subroutine fdm_validate_transverse_ghosts
!################################################################
!################################################################
! Potential operator (Kick): exp(-i Phi dt / hbar)
! Local pointwise rotation in real space
!################################################################
subroutine fdm_kick(ilevel, dt_loc)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel
  real(dp),intent(in)::dt_loc

  integer::igrid,ind,i,icell,covered_count
  logical::kick_covered
  real(dp)::phase,cos_p,sin_p,re_old,im_old,phase2,norm_error

  if(hbar_code <= 0.0d0) return

  ! The probe rotates the covered base representation used by the FFT.
  ! The fine level keeps its own ordinary potential kick.
  kick_covered=fdm_fft_covered_kick_probe.and.ilevel==levelmin
  covered_count=0
  phase2=0.0d0
  norm_error=0.0d0
!$omp parallel do collapse(2) &
!$omp& private(igrid,icell,phase,cos_p,sin_p,re_old,im_old) &
!$omp& reduction(+:covered_count,phase2) reduction(max:norm_error) schedule(static)
  do ind=1,twotondim
     do i=1,active(ilevel)%ngrid
        igrid = active(ilevel)%igrid(i)
        icell = ICELL_OF(igrid,ind)
        if(son(icell)==0.or.kick_covered) then
           ! Schrödinger: i*hbar*dpsi/dt = m*Phi*psi
           ! => dpsi/dt = -i*(Phi/hbar)*psi
           ! => psi(t+dt) = psi(t) * exp(-i*Phi*dt/hbar)
           ! exp(-i*theta) = cos(theta) - i*sin(theta)
           ! where theta = Phi*dt/hbar
           phase = phi(icell) * dt_loc / hbar_code

           cos_p = cos(phase)
           sin_p = sin(phase)

           re_old = psi_re(icell)
           im_old = psi_im(icell)

           ! psi_new = psi * exp(-i*phase) = (re+i*im)*(cos-i*sin)
           psi_re(icell) =  re_old*cos_p + im_old*sin_p
           psi_im(icell) = -re_old*sin_p + im_old*cos_p
           if(kick_covered.and.son(icell)/=0)then
              covered_count=covered_count+1
              phase2=phase2+phase**2
              norm_error=max(norm_error,abs((psi_re(icell)-re_old)*(psi_re(icell)+re_old) &
                   +(psi_im(icell)-im_old)*(psi_im(icell)+im_old)))
           end if
        end if
     end do
  end do
!$omp end parallel do

  if(kick_covered.and.covered_count>0)then
     write(*,'(A,1X,3(I0,1X),3(ES25.16E3,1X))') 'RAR_FDM_COVERED_KICK_V1', &
          nstep_coarse,ilevel,covered_count,dt_loc,sqrt(phase2/dble(covered_count)),norm_error
  end if

end subroutine fdm_kick
!################################################################
!################################################################
! Compute hbar_code from physical constants and code units
! Called once at initialization
!################################################################
subroutine fdm_compute_hbar()
  use amr_commons
  use fdm_commons
  implicit none

  real(dp)::scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2
  real(dp)::m_axion_g

  call units(scale_l, scale_t, scale_d, scale_v, scale_nH, scale_T2)

  ! m_axion in grams: m [eV] * eV_to_erg / c^2
  m_axion_g = m_axion * eV_to_erg / c_light**2

  ! hbar_code = hbar_cgs / (m_axion * scale_l * scale_v)
  ! This is the effective Planck constant in code units
  hbar_code = hbar_cgs / (m_axion_g * scale_l * scale_v)

  if(myid==1) then
     write(*,'(A,ES10.3,A)') ' FDM: m_axion = ', m_axion, ' eV'
     write(*,'(A,ES10.3)')   '   m_axion [g] = ', m_axion_g
     write(*,'(A,ES10.3)')   '   hbar_code   = ', hbar_code
     write(*,'(A,ES10.3,A)') '   lambda_dB(100km/s) = ', &
          2.0d0*acos(-1.0d0)*hbar_code/(100.0d5/scale_v) * scale_l/3.0857d21, ' kpc'
  end if

  ! Initialize HJM hybrid solver if enabled
  call fdm_hjm_init()

end subroutine fdm_compute_hbar
!################################################################
!################################################################
! Initialize psi from the grafic initial conditions (Madelung transform)
! For fresh start (nrestart=0):
!   amplitude  |psi| = sqrt(rho),  rho = 1 + dfact*delta   (from ic_deltac)
!   phase      theta = phi_v / hbar_code,
!              where phi_v is the velocity potential, nabla phi_v = v_code,
!              solved by FFT on the periodic base grid from ic_velc{x,y,z}.
!   psi_re = |psi|*cos(theta),  psi_im = |psi|*sin(theta)
! The phase solve requires FFTW (-DUSE_FFTW); without it the wavefunction is
! initialized with zero phase (amplitude only) and a warning is emitted.
!################################################################
subroutine fdm_init_psi()
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel,igrid,ind,icell,info,i1,i2,i3
  integer::ix,iy,iz,nx_loc,ng1,ng2,ng3
  integer(i8b)::N_total,idx
  real(dp)::dx,dxL,scale,dx_loc,rho_cell,theta_cell,amp
  real(dp)::dm_share
  real(dp)::xx1,xx2,xx3,p1,p2,p3,mass_loc,mass_glob
  real(dp),dimension(1:3)::skip_loc
  real(dp),dimension(1:twotondim,1:3)::xc
  real(dp),allocatable::rho_3d(:),theta_3d(:)
  real(kind=4),allocatable::init_plane(:,:)
  character(LEN=256)::filename
  logical::ok,interpolate_phase
  character(len=8)::phase_env
  integer::phase_status,phase_cells
  integer,parameter::tag=2207

  if(.not.use_fdm) return

  ! Phase-only control for the periodic all-wave composite experiment.
  call get_environment_variable('RAR_FDM_INTERPOLATE_SEED_PHASE',phase_env,status=phase_status)
  interpolate_phase=phase_status==0.and.trim(phase_env)=='1'
  if(interpolate_phase)then
     if(ncpu/=1.or.ndim/=3.or.nlevelmax/=levelmin+1.or.nboundary/=0.or. &
          fdm_use_hjm.or.fdm_dual_soliton_ic.or..not.fdm_composite_kinetic.or..not.ic_refmap_fixed)then
        write(*,*)'ERROR: FDM seed phase control requires a fixed periodic single-rank composite wave mesh'
        call clean_stop
     end if
#ifndef USE_FFTW
     write(*,*)'ERROR: FDM seed phase control requires a real periodic FFT phase'
     call clean_stop
#endif
  end if

  if(fdm_direct_wave_ic)then
     if(interpolate_phase)then
        if(myid==1)write(*,*)'ERROR: direct wave IC cannot interpolate an unrelated seed phase'
        call clean_stop
     end if
     call fdm_init_direct_psi()
     return
  end if

  ! A controlled two-soliton seed bypasses grafic density/velocity fields.
  ! It is intentionally all-wave: a coherent superposition has no unique
  ! single-stream Madelung representation in the overlap region.
  if(fdm_dual_soliton_ic)then
     call fdm_init_dual_soliton_psi()
     return
  end if

#if defined(USE_FFTW) && !defined(WITHOUTMPI)
  ! Multi-rank: fully distributed init (FFTW-MPI slabs, no full-grid arrays).
  if(ncpu > 1) then
     call fdm_init_psi_distributed()
     return
  end if
#endif

  ! Base (levelmin) grafic grid dimensions
  ng1 = n1(levelmin); ng2 = n2(levelmin); ng3 = n3(levelmin)
  N_total = int(ng1,i8b)*int(ng2,i8b)*int(ng3,i8b)
  nx_loc = icoarse_max - icoarse_min + 1
  scale = boxlen/dble(nx_loc)
  dxL = 0.5d0**levelmin
  dx_loc = dxL*scale
  if(interpolate_phase)then
     if(nx_loc/=1.or.jcoarse_max/=jcoarse_min.or.kcoarse_max/=kcoarse_min.or. &
          any([ng1,ng2,ng3]/=2**levelmin).or.hbar_code<=0.0d0.or. &
          any([xoff1(levelmin),xoff2(levelmin),xoff3(levelmin)]/=0.0d0))then
        write(*,*)'ERROR: FDM seed phase control requires a full unshifted cubic GRAFIC lattice'
        call clean_stop
     end if
  end if
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)

  ! DM share of total matter: with hydro the gas carries Omega_b, so
  ! |psi|^2 must average (1 - Omega_b/Omega_m) for the total Poisson
  ! source to have mean 1 (mirrors the particle-mass convention).
  dm_share = 1.0d0
  if(hydro .and. omega_m > 0.0d0) dm_share = 1.0d0 - omega_b/omega_m
  if(myid==1) write(*,'(A,F8.5)') ' FDM: DM share of total matter = ', dm_share

  allocate(rho_3d(1:N_total))
  allocate(theta_3d(1:N_total))
  rho_3d = 1.0d0      ! mean density (overwritten if a density IC is found)
  theta_3d = 0.0d0    ! zero-phase default

  !-------------------------------------------------------------
  ! Amplitude: read density overdensity, rho = 1 + dfact*delta
  ! (rank 1 reads each plane, broadcasts to all ranks)
  !-------------------------------------------------------------
  allocate(init_plane(1:ng1,1:ng2))
  filename = TRIM(initfile(levelmin))//'/ic_deltac'
  INQUIRE(file=filename,exist=ok)
  if(.not.ok)then
     filename = TRIM(initfile(levelmin))//'/ic_deltab'
     INQUIRE(file=filename,exist=ok)
  end if
  if(ok)then
     if(myid==1)write(*,*)' FDM: reading density IC '//TRIM(filename)
     if(myid==1)then
        open(10,file=filename,form='unformatted')
        rewind 10
        read(10) ! skip header
     end if
     do i3=1,ng3
        if(myid==1)then
           read(10) ((init_plane(i1,i2),i1=1,ng1),i2=1,ng2)
        else
           init_plane = 0.0
        end if
#ifndef WITHOUTMPI
        call MPI_BCAST(init_plane,ng1*ng2,MPI_REAL,0,MPI_COMM_WORLD,info)
#endif
        do i2=1,ng2
           do i1=1,ng1
              idx = int(i1,i8b)+int(i2-1,i8b)*int(ng1,i8b) &
                   +int(i3-1,i8b)*int(ng1,i8b)*int(ng2,i8b)
              rho_3d(idx) = 1.0d0 + dfact(levelmin)*dble(init_plane(i1,i2))
           end do
        end do
     end do
     if(myid==1)close(10)
  else
     if(myid==1)write(*,*)' FDM WARNING: no density IC (ic_deltac/ic_deltab) found, using rho=1'
  end if
  deallocate(init_plane)

  !-------------------------------------------------------------
  ! Phase: solve velocity potential by FFT (rank 1), broadcast theta
  !-------------------------------------------------------------
#ifdef USE_FFTW
  if(hbar_code <= 0.0d0)then
     if(myid==1)write(*,*)' FDM WARNING: hbar_code <= 0, initializing psi with zero phase'
  else
     if(myid==1) call fdm_init_phase_fft(ng1,ng2,ng3,N_total,dx_loc,theta_3d)
#ifndef WITHOUTMPI
     call MPI_BCAST(theta_3d,int(N_total),MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,info)
#endif
  end if
#else
  if(myid==1)write(*,*)' FDM WARNING: USE_FFTW not enabled — psi initialized with zero phase (no velocity potential)'
#endif

  !-------------------------------------------------------------
  ! Seed all AMR cells. The base FFT needs covered cells before restriction.
  !-------------------------------------------------------------
  mass_loc = 0.0d0
  phase_cells=0
  do ilevel=levelmin,nlevelmax
     dx = 0.5d0**ilevel
     do ind=1,twotondim
        iz=(ind-1)/4
        iy=(ind-1-4*iz)/2
        ix=(ind-1-2*iy-4*iz)
        if(ndim>0)xc(ind,1)=(dble(ix)-0.5d0)*dx
        if(ndim>1)xc(ind,2)=(dble(iy)-0.5d0)*dx
        if(ndim>2)xc(ind,3)=(dble(iz)-0.5d0)*dx
     end do
     do ind=1,twotondim
        igrid = headl(myid, ilevel)
        do while(igrid > 0)
           icell = ICELL_OF(igrid,ind)
           ! Map cell centre onto the levelmin grafic grid
           p1 = xg(igrid,1)+xc(ind,1)-skip_loc(1)
           p2 = xg(igrid,2)+xc(ind,2)-skip_loc(2)
           p3 = xg(igrid,3)+xc(ind,3)-skip_loc(3)
           xx1=(p1*(dxini(levelmin)/dxL)-xoff1(levelmin))/dxini(levelmin)
           xx2=(p2*(dxini(levelmin)/dxL)-xoff2(levelmin))/dxini(levelmin)
           xx3=(p3*(dxini(levelmin)/dxL)-xoff3(levelmin))/dxini(levelmin)
           i1=max(1,min(ng1,int(xx1)+1))
           i2=max(1,min(ng2,int(xx2)+1))
           i3=max(1,min(ng3,int(xx3)+1))
           idx = int(i1,i8b)+int(i2-1,i8b)*int(ng1,i8b) &
                +int(i3-1,i8b)*int(ng1,i8b)*int(ng2,i8b)
           rho_cell = dm_share*max(rho_3d(idx),0.0d0)
           theta_cell = theta_3d(idx)
           if(interpolate_phase.and.ilevel>levelmin)then
              ! FFT theta is an unwrapped periodic scalar with zero winding.
              ! The half-cell shift places the sample on the lattice of parent centres.
              theta_cell=phase_at_fine_centre([xx1,xx2,xx3]-0.5d0)
              phase_cells=phase_cells+1
           end if
           if(fdm_use_hjm .and. ilevel < fdm_first_wave_level)then
              ! Fluid level: store (rho, S) with S unwrapped
              psi_re(icell) = rho_cell
              psi_im(icell) = hbar_code*theta_cell
           else
              amp = sqrt(rho_cell)
              psi_re(icell) = amp*cos(theta_cell)
              psi_im(icell) = amp*sin(theta_cell)
           end if
           if(son(icell) == 0) mass_loc = mass_loc + rho_cell * dx**3
           igrid = next(igrid)
        end do
     end do
  end do

  if(interpolate_phase)then
     if(phase_cells<=0)then
        write(*,*)'ERROR: FDM seed phase control found no fine cells'
        call clean_stop
     end if
     write(*,'(A,1X,I0)') 'RAR_FDM_INTERPOLATE_SEED_PHASE_V1',phase_cells
  end if
  deallocate(rho_3d,theta_3d)

#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(mass_loc, mass_glob, 1, MPI_DOUBLE_PRECISION, &
       MPI_SUM, MPI_COMM_WORLD, info)
#else
  mass_glob = mass_loc
#endif

  ! Ghost zones for psi at every level
  do ilevel=levelmin,nlevelmax
     call make_virtual_fine_dp(psi_re(1), ilevel)
     call make_virtual_fine_dp(psi_im(1), ilevel)
  end do

  if(myid==1) write(*,'(A,ES12.5)') ' FDM: initial |psi|^2 total mass = ', mass_glob

contains

  real(dp) function phase_at_fine_centre(position) result(value)
    real(dp),intent(in)::position(3)
    integer::lower(3),shift(3),cell(3),corner
    integer(i8b)::address
    real(dp)::fraction(3),weight(3)

    lower=floor(position)
    fraction=position-dble(lower)
    value=0.0d0
    do corner=0,7
       shift=[ibits(corner,0,1),ibits(corner,1,1),ibits(corner,2,1)]
       cell=modulo(lower+shift,[ng1,ng2,ng3])
       address=1_i8b+int(cell(1),i8b)+int(ng1,i8b)*(int(cell(2),i8b)+int(ng2,i8b)*int(cell(3),i8b))
       weight=merge(fraction,1.0d0-fraction,shift==1)
       value=value+product(weight)*theta_3d(address)
    end do
  end function phase_at_fine_centre

end subroutine fdm_init_psi

!################################################################
! Read cell-centred real/imaginary wave amplitudes in code density units.
! Unlike the cosmological Madelung reader, no background or matter share
! is applied. Each input is a native single-precision GRAFIC plane file.
!################################################################
subroutine fdm_init_direct_psi()
  use amr_commons
  use fdm_commons
  use poisson_commons, only: psi_re,psi_im
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::n,component,z,unit,ios,info,ind,igrid,icell,i1,i2,i3
  integer::file_nx,file_ny,file_nz,ix,iy,iz
  integer(i8b)::count_local,count_global,expected_count
  real(dp)::dx,volume,expected_mass,mass_local,mass_global
  real(dp),dimension(3)::offset
  real(sp)::file_dx,off1,off2,off3
  real(sp),allocatable::field(:,:,:)
  character(len=256)::filename

  if(cosmo.or.fdm_use_hjm.or.fdm_dual_soliton_ic.or.nlevelmax/=levelmin.or. &
       ndim/=3.or.nboundary/=0.or.simple_boundary.or.hbar_code<=0d0.or. &
       icoarse_max/=icoarse_min.or.jcoarse_max/=jcoarse_min.or.kcoarse_max/=kcoarse_min)then
     if(myid==1)write(*,*)'ERROR: invalid mesh for direct complex wave IC'
     call clean_stop
  end if
  n=2**levelmin
  if(any([n1(levelmin),n2(levelmin),n3(levelmin)]/=n).or. &
       any([xoff1(levelmin),xoff2(levelmin),xoff3(levelmin)]/=0d0))then
     if(myid==1)write(*,*)'ERROR: direct wave IC requires the full unshifted base lattice'
     call clean_stop
  end if
  dx=1d0/dble(n)
  volume=(boxlen*dx)**3
  allocate(field(n,n,n))
  expected_mass=0d0
  do component=1,2
     if(component==1)then
        filename=trim(initfile(levelmin))//'/ic_psire'
     else
        filename=trim(initfile(levelmin))//'/ic_psiim'
     end if
     if(myid==1)then
        open(newunit=unit,file=filename,status='old',form='unformatted',action='read',iostat=ios)
        if(ios/=0)then
           write(*,*)'ERROR: cannot open direct wave IC ',trim(filename)
           call clean_stop
        end if
        read(unit,iostat=ios)file_nx,file_ny,file_nz,file_dx,off1,off2,off3
        if(ios/=0)then
           write(*,*)'ERROR: invalid direct wave IC header ',trim(filename)
           call clean_stop
        end if
        if(any([file_nx,file_ny,file_nz]/=n).or.any([off1,off2,off3]/=0.0_sp).or. &
             .not.ieee_is_finite(file_dx).or.abs(dble(file_dx)-dxini(levelmin))>1d-7*dxini(levelmin))then
           write(*,*)'ERROR: direct complex wave IC geometry mismatch ',trim(filename)
           call clean_stop
        end if
     end if
     do z=1,n
        if(myid==1)then
           read(unit,iostat=ios)field(:,:,z)
           if(ios/=0.or..not.all(ieee_is_finite(field(:,:,z))))then
              write(*,*)'ERROR: invalid direct wave plane ',trim(filename),z
              call clean_stop
           end if
           expected_mass=expected_mass+sum(dble(field(:,:,z))**2)*volume
        end if
#ifndef WITHOUTMPI
        call MPI_BCAST(field(:,:,z),n*n,MPI_REAL,0,MPI_COMM_WORLD,info)
#endif
     end do
     if(myid==1)then
        read(unit,iostat=ios)
        if(ios>=0)then
           write(*,*)'ERROR: extra records in direct wave IC ',trim(filename)
           call clean_stop
        end if
        close(unit)
     end if
     count_local=0_i8b
     do ind=1,twotondim
        iz=(ind-1)/4
        iy=(ind-1-4*iz)/2
        ix=ind-1-2*iy-4*iz
        offset=(dble([ix,iy,iz])-0.5d0)*dx
        igrid=headl(myid,levelmin)
        do while(igrid>0)
           icell=ICELL_OF(igrid,ind)
           i1=floor((xg(igrid,1)+offset(1)-dble(icoarse_min))/dx)+1
           i2=floor((xg(igrid,2)+offset(2)-dble(jcoarse_min))/dx)+1
           i3=floor((xg(igrid,3)+offset(3)-dble(kcoarse_min))/dx)+1
           if(any([i1,i2,i3]<1).or.any([i1,i2,i3]>n).or.son(icell)/=0)then
              if(myid==1)write(*,*)'ERROR: direct wave IC cell is outside the uniform lattice'
              call clean_stop
           end if
           if(component==1)then
              psi_re(icell)=dble(field(i1,i2,i3))
           else
              psi_im(icell)=dble(field(i1,i2,i3))
           end if
           count_local=count_local+1_i8b
           igrid=next(igrid)
        end do
     end do
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(count_local,count_global,1,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,info)
#else
     count_global=count_local
#endif
     expected_count=int(n,i8b)**3
     if(count_global/=expected_count)then
        if(myid==1)write(*,*)'ERROR: direct wave IC lattice coverage mismatch'
        call clean_stop
     end if
  end do
  deallocate(field)
  mass_local=0d0
  do ind=1,twotondim
     igrid=headl(myid,levelmin)
     do while(igrid>0)
        icell=ICELL_OF(igrid,ind)
        mass_local=mass_local+(psi_re(icell)**2+psi_im(icell)**2)*volume
        igrid=next(igrid)
     end do
  end do
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(mass_local,mass_global,1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_BCAST(expected_mass,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,info)
#else
  mass_global=mass_local
#endif
  if(expected_mass<=0d0.or..not.ieee_is_finite(mass_global).or. &
       abs(mass_global-expected_mass)>1d-9*expected_mass)then
     if(myid==1)write(*,*)'ERROR: direct wave IC mass mismatch ',mass_global,expected_mass
     call clean_stop
  end if
  call make_virtual_fine_dp(psi_re(1),levelmin)
  call make_virtual_fine_dp(psi_im(1),levelmin)
  if(myid==1)write(*,'(A,1X,I0,2(1X,ES25.16E3))') 'RAR_FDM_DIRECT_WAVE_IC_V1', &
       count_global,mass_global,expected_mass
end subroutine fdm_init_direct_psi
!################################################################
!################################################################
! Controlled all-wave dual-soliton initial condition for pure-FDM zooms.
!
! The seed is psi=psi_1+psi_2, where each density profile is
! rho_i=rho0_i/[1+c(r/rc_i)^2]^8 and its phase contains an independently
! specified bulk velocity and relative phase.  It is a parameterized seed,
! not a claim that the two-core state is already a relaxed merger remnant.
! A relaxation/conservation check and the ordinary two-row ic_sink input are
! mandatory before it can be used for a physical outer-halo calibration.
!################################################################
subroutine fdm_init_dual_soliton_psi()
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel,igrid,ind,icell,i,idim,info
  integer::ix,iy,iz
  real(dp)::dx,rho1,rho2,amp1,amp2,theta1,theta2,r1sq,r2sq
  real(dp)::mass_loc,mass_glob,psi_r,psi_i
  real(dp),dimension(1:3)::xcell,delta1,delta2
  real(dp),dimension(1:twotondim,1:3)::xc

  if(.not.use_fdm) return
  if(ndim/=3)then
     if(myid==1) write(*,'(A)') 'ERROR: dual-soliton FDM IC requires NDIM=3'
     call clean_stop
  end if
  if(hbar_code<=0.0d0)then
     if(myid==1) write(*,'(A)') 'ERROR: dual-soliton FDM IC requires hbar_code > 0'
     call clean_stop
  end if
  if(any(fdm_dual_soliton_rho0<=0.0d0) .or. &
       & any(fdm_dual_soliton_rc_box<=0.0d0) .or. &
       & any(fdm_dual_soliton_rc_box>=0.5d0) .or. &
       & fdm_dual_soliton_profile_c<=0.0d0)then
     if(myid==1) write(*,'(A)') 'ERROR: invalid dual-soliton FDM IC profile'
     call clean_stop
  end if
  if(any(fdm_dual_soliton_center_box<0.0d0) .or. &
       & any(fdm_dual_soliton_center_box>=1.0d0))then
     if(myid==1) write(*,'(A)') 'ERROR: dual-soliton centres must lie in [0,1)'
     call clean_stop
  end if
  if(fdm_use_hjm .and. fdm_first_wave_level>levelmin)then
     if(myid==1) write(*,'(A)') &
          'ERROR: coherent dual-soliton IC requires all-wave levels (no HJM seam)'
     call clean_stop
  end if

  mass_loc=0.0d0
  do ilevel=levelmin,nlevelmax
     dx=0.5d0**ilevel
     do ind=1,twotondim
        iz=(ind-1)/4
        iy=(ind-1-4*iz)/2
        ix=ind-1-2*iy-4*iz
        xc(ind,1)=(dble(ix)-0.5d0)*dx
        xc(ind,2)=(dble(iy)-0.5d0)*dx
        xc(ind,3)=(dble(iz)-0.5d0)*dx
     end do
     do ind=1,twotondim
        igrid=headl(myid,ilevel)
        do while(igrid>0)
           icell=ICELL_OF(igrid,ind)
           if(son(icell)==0)then
              xcell(1:3)=xg(igrid,1:3)+xc(ind,1:3)
              delta1=xcell-fdm_dual_soliton_center_box(1,1:3)
              delta2=xcell-fdm_dual_soliton_center_box(2,1:3)
              do idim=1,3
                 delta1(idim)=delta1(idim)-dnint(delta1(idim))
                 delta2(idim)=delta2(idim)-dnint(delta2(idim))
              end do
              r1sq=sum(delta1**2)
              r2sq=sum(delta2**2)
              rho1=fdm_dual_soliton_rho0(1)/ &
                   & (1.0d0+fdm_dual_soliton_profile_c*r1sq/ &
                   & fdm_dual_soliton_rc_box(1)**2)**8
              rho2=fdm_dual_soliton_rho0(2)/ &
                   & (1.0d0+fdm_dual_soliton_profile_c*r2sq/ &
                   & fdm_dual_soliton_rc_box(2)**2)**8
              amp1=sqrt(rho1)
              amp2=sqrt(rho2)
              theta1=fdm_dual_soliton_phase(1)+sum( &
                   & fdm_dual_soliton_velocity(1,1:3)*delta1)/hbar_code
              theta2=fdm_dual_soliton_phase(2)+sum( &
                   & fdm_dual_soliton_velocity(2,1:3)*delta2)/hbar_code
              psi_r=amp1*cos(theta1)+amp2*cos(theta2)
              psi_i=amp1*sin(theta1)+amp2*sin(theta2)
              psi_re(icell)=psi_r
              psi_im(icell)=psi_i
              mass_loc=mass_loc+(psi_r**2+psi_i**2)*dx**ndim
           end if
           igrid=next(igrid)
        end do
     end do
  end do

#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(mass_loc,mass_glob,1,MPI_DOUBLE_PRECISION, &
       & MPI_SUM,MPI_COMM_WORLD,info)
#else
  mass_glob=mass_loc
#endif
  do ilevel=levelmin,nlevelmax
     call make_virtual_fine_dp(psi_re(1),ilevel)
     call make_virtual_fine_dp(psi_im(1),ilevel)
  end do
  if(myid==1)then
     write(*,'(A,ES12.5)') ' FDM: dual-soliton initial |psi|^2 mass = ',mass_glob
     write(*,'(A)') ' FDM: dual-soliton seed requires relaxation/conservation validation'
  end if
end subroutine fdm_init_dual_soliton_psi
#if defined(USE_FFTW) && !defined(WITHOUTMPI)
!################################################################
! Fully distributed Madelung init for psi (multi-rank).
!
! Memory model: NO full N_total array is ever held on any rank.
!   * The levelmin grafic grid is decomposed into FFTW-MPI slabs along
!     the i3 (plane) axis -- rank r owns planes [start0+1 .. start0+loc_n0].
!   * Density (rho) and phase (theta) are computed only on the local slab.
!   * psi = sqrt(rho)*exp(i*theta) is formed on the slab, then delivered to
!     each rank's AMR leaf cells by a request/reply MPI_Alltoallv gather.
!
! This mirrors the slab decomposition of fdm_drift_fft_distributed but uses
! a one-shot Alltoallv gather (init runs once) instead of cached sparse P2P.
!################################################################
subroutine fdm_init_psi_distributed()
  use amr_commons
  use poisson_commons
  use fdm_commons
  use iso_c_binding
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  include 'mpif.h'
  include 'fftw3-mpi.f03'

  integer::ng1,ng2,ng3,nx_loc
  integer::ilevel,ind,icell,igrid,info
  integer::i1,i2,i3,ix,iy,iz,zl
  integer::owner,irank,p
  integer(i8b)::N_total,gidx,locsize,lidx
  integer(C_INTPTR_T)::loc_n0,start0,alloc_local
  integer::loc_n0_i,start0_i
  real(dp)::dx,dxL,scale,dx_loc,amp,rho_c,re,im,dvol
  real(dp)::dm_share
  real(dp)::p1,p2,p3,xx1,xx2,xx3
  real(dp),dimension(1:3)::skip_loc
  real(dp),dimension(1:twotondim,1:3)::xc
  real(dp)::mass_loc,mass_glob

  real(dp),allocatable::theta_slab(:)      ! 0:locsize-1
  real(dp),allocatable::rho_slab(:)
  real(dp),allocatable::psislab_re(:),psislab_im(:)
  real(kind=4),allocatable::init_plane(:,:)
  character(LEN=256)::filename
  logical::ok

  integer,allocatable::start0_all(:),locn0_all(:)
  integer,allocatable::scount(:),rcount(:),sdispls(:),rdispls(:),pos(:)
  integer,allocatable::scount2(:),rcount2(:),sdispls2(:),rdispls2(:)
  integer(i8b),allocatable::send_gidx(:),recv_gidx(:)
  integer,allocatable::cellmap(:)
  integer,allocatable::cell_level(:)
  real(dp),allocatable::leaf_volume(:)
  real(dp),allocatable::reply(:),recvreply(:)
  integer::n_cells,n_recv,slot,s

  ! ---- Grid / unit setup (identical to serial fdm_init_psi) ----
  ! DM share: gas carries Omega_b under hydro (see serial routine)
  dm_share = 1.0d0
  if(hydro .and. omega_m > 0.0d0) dm_share = 1.0d0 - omega_b/omega_m
  if(myid==1) write(*,'(A,F8.5)') ' FDM: DM share of total matter = ', dm_share
  ng1 = n1(levelmin); ng2 = n2(levelmin); ng3 = n3(levelmin)
  N_total = int(ng1,i8b)*int(ng2,i8b)*int(ng3,i8b)
  nx_loc = icoarse_max - icoarse_min + 1
  scale = boxlen/dble(nx_loc)
  dxL = 0.5d0**levelmin
  dx_loc = dxL*scale
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)

  ! ---- FFTW-MPI slab decomposition along i3 (plane) axis ----
  ! Logical FFT array has dims (ng3,ng2,ng1): first axis = i3 (distributed),
  ! last axis = i1 (contiguous, matches grafic plane storage i1-fastest).
  call fftw_mpi_init()
  alloc_local = fftw_mpi_local_size_3d( &
       int(ng3,C_INTPTR_T), int(ng2,C_INTPTR_T), int(ng1,C_INTPTR_T), &
       MPI_COMM_WORLD, loc_n0, start0)
  loc_n0_i = int(loc_n0); start0_i = int(start0)
  locsize = int(loc_n0,i8b)*int(ng2,i8b)*int(ng1,i8b)

  allocate(theta_slab(0:max(locsize,1_i8b)-1))
  allocate(rho_slab(0:max(locsize,1_i8b)-1))
  theta_slab = 0.0d0
  rho_slab   = 1.0d0

  ! ---- Phase: distributed velocity-potential FFT -> theta on slab ----
  if(hbar_code <= 0.0d0)then
     if(myid==1)write(*,*)' FDM WARNING: hbar_code <= 0, initializing psi with zero phase'
  else
     call fdm_init_phase_fft_dist(ng1,ng2,ng3,loc_n0,start0,alloc_local, &
          dx_loc,theta_slab,locsize)
  end if

  ! ---- Amplitude: read density IC plane-by-plane, keep only local slab ----
  allocate(init_plane(1:ng1,1:ng2))
  filename = TRIM(initfile(levelmin))//'/ic_deltac'
  INQUIRE(file=filename,exist=ok)
  if(.not.ok)then
     filename = TRIM(initfile(levelmin))//'/ic_deltab'
     INQUIRE(file=filename,exist=ok)
  end if
  if(ok)then
     if(myid==1)write(*,*)' FDM: reading density IC '//TRIM(filename)
     if(myid==1)then
        open(10,file=filename,form='unformatted')
        rewind 10
        read(10) ! skip header
     end if
     do i3=1,ng3
        if(myid==1)then
           read(10) ((init_plane(i1,i2),i1=1,ng1),i2=1,ng2)
        else
           init_plane = 0.0
        end if
        call MPI_BCAST(init_plane,ng1*ng2,MPI_REAL,0,MPI_COMM_WORLD,info)
        if(i3-1>=start0_i .and. i3-1<start0_i+loc_n0_i)then
           zl = i3-1-start0_i
           do i2=1,ng2
              do i1=1,ng1
                 lidx = int(zl,i8b)*int(ng2,i8b)*int(ng1,i8b) &
                      + int(i2-1,i8b)*int(ng1,i8b) + int(i1-1,i8b)
                 rho_slab(lidx) = 1.0d0 + dfact(levelmin)*dble(init_plane(i1,i2))
              end do
           end do
        end if
     end do
     if(myid==1)close(10)
  else
     if(myid==1)write(*,*)' FDM WARNING: no density IC (ic_deltac/ic_deltab) found, using rho=1'
  end if
  deallocate(init_plane)

  ! ---- Form the slab field ----
  ! Hybrid: ship (rho, S=hbar*theta) so fluid levels can store the
  ! UNWRAPPED action directly (atan2 of psi would wrap S and break
  ! HJM at large boxes where |dS| per cell > pi*hbar).
  ! Pure wave: ship psi = sqrt(rho)*exp(i theta) as before.
  allocate(psislab_re(0:max(locsize,1_i8b)-1))
  allocate(psislab_im(0:max(locsize,1_i8b)-1))
  if(fdm_use_hjm)then
     do lidx=0,locsize-1
        psislab_re(lidx) = dm_share*max(rho_slab(lidx),0.0d0)
        psislab_im(lidx) = hbar_code*theta_slab(lidx)
     end do
  else
     do lidx=0,locsize-1
        rho_c = dm_share*max(rho_slab(lidx),0.0d0)
        amp = sqrt(rho_c)
        psislab_re(lidx) = amp*cos(theta_slab(lidx))
        psislab_im(lidx) = amp*sin(theta_slab(lidx))
     end do
  end if
  deallocate(theta_slab,rho_slab)

  ! ---- Slab ownership table (which rank owns each i3 plane) ----
  allocate(start0_all(ncpu),locn0_all(ncpu))
  call MPI_ALLGATHER(start0_i,1,MPI_INTEGER,start0_all,1,MPI_INTEGER,MPI_COMM_WORLD,info)
  call MPI_ALLGATHER(loc_n0_i,1,MPI_INTEGER,locn0_all,1,MPI_INTEGER,MPI_COMM_WORLD,info)

  ! ================================================================
  ! Gather slab psi -> local AMR cells including covered parents (request/reply Alltoallv)
  ! ================================================================
  allocate(scount(0:ncpu-1),rcount(0:ncpu-1))
  allocate(sdispls(0:ncpu-1),rdispls(0:ncpu-1),pos(0:ncpu-1))
  scount = 0

  ! Pass 1: count requests per owning rank
  n_cells = 0
  do ilevel=levelmin,nlevelmax
     dx = 0.5d0**ilevel
     do ind=1,twotondim
        iz=(ind-1)/4; iy=(ind-1-4*iz)/2; ix=(ind-1-2*iy-4*iz)
        if(ndim>0)xc(ind,1)=(dble(ix)-0.5d0)*dx
        if(ndim>1)xc(ind,2)=(dble(iy)-0.5d0)*dx
        if(ndim>2)xc(ind,3)=(dble(iz)-0.5d0)*dx
     end do
     do ind=1,twotondim
        igrid = headl(myid, ilevel)
        do while(igrid > 0)
           icell = ICELL_OF(igrid,ind)
           p1 = xg(igrid,1)+xc(ind,1)-skip_loc(1)
           p2 = xg(igrid,2)+xc(ind,2)-skip_loc(2)
           p3 = xg(igrid,3)+xc(ind,3)-skip_loc(3)
           xx1=(p1*(dxini(levelmin)/dxL)-xoff1(levelmin))/dxini(levelmin)
           xx2=(p2*(dxini(levelmin)/dxL)-xoff2(levelmin))/dxini(levelmin)
           xx3=(p3*(dxini(levelmin)/dxL)-xoff3(levelmin))/dxini(levelmin)
           i3=max(1,min(ng3,int(xx3)+1))
           owner = slab_owner(i3,start0_all,locn0_all,ncpu)
           scount(owner) = scount(owner) + 1
           n_cells = n_cells + 1
           igrid = next(igrid)
        end do
     end do
  end do

  sdispls(0) = 0
  do irank=1,ncpu-1
     sdispls(irank) = sdispls(irank-1) + scount(irank-1)
  end do

  allocate(send_gidx(max(n_cells,1)))
  allocate(cellmap(max(n_cells,1)))
  allocate(leaf_volume(max(n_cells,1)))
  allocate(cell_level(max(n_cells,1)))
  pos = sdispls

  ! Pass 2: fill request buffers (bucketed by owner), record cell back-map
  do ilevel=levelmin,nlevelmax
     dx = 0.5d0**ilevel
     dvol = dx**3
     do ind=1,twotondim
        iz=(ind-1)/4; iy=(ind-1-4*iz)/2; ix=(ind-1-2*iy-4*iz)
        if(ndim>0)xc(ind,1)=(dble(ix)-0.5d0)*dx
        if(ndim>1)xc(ind,2)=(dble(iy)-0.5d0)*dx
        if(ndim>2)xc(ind,3)=(dble(iz)-0.5d0)*dx
     end do
     do ind=1,twotondim
        igrid = headl(myid, ilevel)
        do while(igrid > 0)
           icell = ICELL_OF(igrid,ind)
           p1 = xg(igrid,1)+xc(ind,1)-skip_loc(1)
           p2 = xg(igrid,2)+xc(ind,2)-skip_loc(2)
           p3 = xg(igrid,3)+xc(ind,3)-skip_loc(3)
           xx1=(p1*(dxini(levelmin)/dxL)-xoff1(levelmin))/dxini(levelmin)
           xx2=(p2*(dxini(levelmin)/dxL)-xoff2(levelmin))/dxini(levelmin)
           xx3=(p3*(dxini(levelmin)/dxL)-xoff3(levelmin))/dxini(levelmin)
           i1=max(1,min(ng1,int(xx1)+1))
           i2=max(1,min(ng2,int(xx2)+1))
           i3=max(1,min(ng3,int(xx3)+1))
           gidx = int(i1-1,i8b)+int(i2-1,i8b)*int(ng1,i8b) &
                +int(i3-1,i8b)*int(ng1,i8b)*int(ng2,i8b)
           owner = slab_owner(i3,start0_all,locn0_all,ncpu)
           slot = pos(owner) + 1            ! 1-based slot
           pos(owner) = pos(owner) + 1
           send_gidx(slot) = gidx
           cellmap(slot)   = icell
           leaf_volume(slot)    = merge(dvol, 0.0d0, son(icell) == 0)
           cell_level(slot)   = ilevel
           igrid = next(igrid)
        end do
     end do
  end do

  ! Exchange request counts and build recv layout
  call MPI_ALLTOALL(scount,1,MPI_INTEGER,rcount,1,MPI_INTEGER,MPI_COMM_WORLD,info)
  rdispls(0) = 0
  do irank=1,ncpu-1
     rdispls(irank) = rdispls(irank-1) + rcount(irank-1)
  end do
  n_recv = rdispls(ncpu-1) + rcount(ncpu-1)

  allocate(recv_gidx(max(n_recv,1)))
  call MPI_ALLTOALLV(send_gidx,scount,sdispls,MPI_INTEGER8, &
       recv_gidx,rcount,rdispls,MPI_INTEGER8,MPI_COMM_WORLD,info)

  ! Owner side: look up psi for each requested grafic index
  allocate(reply(0:max(2*n_recv,1)-1))
  do p=1,n_recv
     gidx = recv_gidx(p)
     i3 = int(gidx/(int(ng1,i8b)*int(ng2,i8b)))
     i2 = int( mod(gidx,int(ng1,i8b)*int(ng2,i8b)) / int(ng1,i8b) )
     i1 = int( mod(gidx,int(ng1,i8b)) )
     zl = i3 - start0_i
     lidx = int(zl,i8b)*int(ng2,i8b)*int(ng1,i8b) &
          + int(i2,i8b)*int(ng1,i8b) + int(i1,i8b)
     reply(2*(p-1))   = psislab_re(lidx)
     reply(2*(p-1)+1) = psislab_im(lidx)
  end do

  ! Reply path: counts/displs are doubled (2 reals per request)
  allocate(scount2(0:ncpu-1),rcount2(0:ncpu-1))
  allocate(sdispls2(0:ncpu-1),rdispls2(0:ncpu-1))
  do irank=0,ncpu-1
     scount2(irank)  = 2*scount(irank)
     rcount2(irank)  = 2*rcount(irank)
     sdispls2(irank) = 2*sdispls(irank)
     rdispls2(irank) = 2*rdispls(irank)
  end do
  allocate(recvreply(0:max(2*n_cells,1)-1))
  ! owner -> requester: send rcount2 (from rdispls2), recv scount2 (into sdispls2)
  call MPI_ALLTOALLV(reply,rcount2,rdispls2,MPI_DOUBLE_PRECISION, &
       recvreply,scount2,sdispls2,MPI_DOUBLE_PRECISION,MPI_COMM_WORLD,info)

  ! Scatter replies back into AMR cells (same order as send_gidx)
  mass_loc = 0.0d0
  if(fdm_use_hjm)then
     ! reply carries (rho, S): fluid levels store as-is (S unwrapped);
     ! wave levels convert to psi.
     do s=1,n_cells
        icell = cellmap(s)
        rho_c = recvreply(2*(s-1))
        if(cell_level(s) < fdm_first_wave_level)then
           psi_re(icell) = rho_c
           psi_im(icell) = recvreply(2*(s-1)+1)
        else
           amp = sqrt(max(rho_c,0.0d0))
           psi_re(icell) = amp*cos(recvreply(2*(s-1)+1)/hbar_code)
           psi_im(icell) = amp*sin(recvreply(2*(s-1)+1)/hbar_code)
        end if
        mass_loc = mass_loc + rho_c*leaf_volume(s)
     end do
  else
     do s=1,n_cells
        icell = cellmap(s)
        re = recvreply(2*(s-1))
        im = recvreply(2*(s-1)+1)
        psi_re(icell) = re
        psi_im(icell) = im
        mass_loc = mass_loc + (re*re+im*im)*leaf_volume(s)
     end do
  end if

  if(fdm_hjm_seed_prolongation/=0)call prolong_hjm_seed()

  call MPI_ALLREDUCE(mass_loc,mass_glob,1,MPI_DOUBLE_PRECISION, &
       MPI_SUM,MPI_COMM_WORLD,info)

  ! Ghost zones for psi at every level
  do ilevel=levelmin,nlevelmax
     call make_virtual_fine_dp(psi_re(1), ilevel)
     call make_virtual_fine_dp(psi_im(1), ilevel)
  end do

  if(myid==1) write(*,'(A,ES12.5)') ' FDM: initial |psi|^2 total mass = ', mass_glob

  deallocate(psislab_re,psislab_im)
  deallocate(start0_all,locn0_all)
  deallocate(scount,rcount,sdispls,rdispls,pos)
  deallocate(scount2,rcount2,sdispls2,rdispls2)
  deallocate(send_gidx,recv_gidx,cellmap,cell_level,leaf_volume,reply,recvreply)

contains

  subroutine prolong_hjm_seed()
    integer::ig,parent_cell,parent_grid,parent_ind,left,right,axis,child,cell,k
    integer::invalid,global_invalid,octs,global_octs,remote,global_remote
    real(dp)::rho_parent,action_parent,dv,direction,rho_new,action_new
    real(dp)::slope_rho(3),slope_action(3),child_rho(twotondim),child_action(twotondim)
    real(dp)::error(3),global_error(3),old_rho,actual_rho,angle
    complex(dp)::average_relative_wave
    logical::valid

    ! The owned parent samples and their MPI halos come from the same original
    ! base-level GRAFIC lattice. Covered parents are valid seed samples.
    call make_virtual_fine_dp(psi_re(1),levelmin)
    call make_virtual_fine_dp(psi_im(1),levelmin)
    dv=(0.5d0**nlevelmax)**3
    invalid=0
    octs=0
    remote=0
    error=0.0d0
    do k=1,active(nlevelmax)%ngrid
       ig=active(nlevelmax)%igrid(k)
       parent_cell=father(ig)
       if(parent_cell<=ncoarse)then
          invalid=invalid+1
          cycle
       end if
       parent_grid=IGRID_OF(parent_cell)
       parent_ind=ICHILD_OF(parent_cell)
       rho_parent=psi_re(parent_cell)
       action_parent=psi_im(parent_cell)
       valid=ieee_is_finite(rho_parent).and.ieee_is_finite(action_parent).and.rho_parent>0.0d0.and.hbar_code>0.0d0
       do axis=1,ndim
          call fdm_neighbor_cell(parent_grid,levelmin,parent_ind,axis,1,left)
          call fdm_neighbor_cell(parent_grid,levelmin,parent_ind,axis,2,right)
          if(min(left,right)<=0)then
             valid=.false.
             exit
          end if
          if(.not.all(ieee_is_finite([psi_re(left),psi_re(right),psi_im(left),psi_im(right)])) &
               .or.min(psi_re(left),psi_re(right))<=0.0d0)then
             valid=.false.
             exit
          end if
          if(max(abs(psi_im(left)-action_parent),abs(psi_im(right)-action_parent))>acos(-1.0d0)*hbar_code)then
             valid=.false.
             exit
          end if
          remote=remote+merge(1,0,cpu_map(left)/=myid)+merge(1,0,cpu_map(right)/=myid)
          slope_rho(axis)=0.0d0
          if(fdm_hjm_seed_prolongation==2)slope_rho(axis)=0.125d0*(psi_re(right)-psi_re(left))
          slope_action(axis)=0.125d0*(psi_im(right)-psi_im(left))
       end do
       if(.not.valid)then
          invalid=invalid+1
          cycle
       end if
       do child=1,twotondim
          cell=ICELL_OF(ig,child)
          old_rho=psi_re(cell)**2+psi_im(cell)**2
          if(son(cell)/=0.or.abs(old_rho-rho_parent)>5.0d-14*rho_parent &
               .or.abs(cmplx(psi_re(cell),psi_im(cell),dp)/sqrt(rho_parent) &
               -cmplx(cos(action_parent/hbar_code),sin(action_parent/hbar_code),dp))>5.0d-14)valid=.false.
          rho_new=rho_parent
          action_new=action_parent
          do axis=1,ndim
             direction=2.0d0*dble(ibits(child-1,axis-1,1))-1.0d0
             rho_new=rho_new+direction*slope_rho(axis)
             action_new=action_new+direction*slope_action(axis)
          end do
          if(.not.all(ieee_is_finite([rho_new,action_new])).or.rho_new<=0.0d0)valid=.false.
          child_rho(child)=rho_new
          child_action(child)=action_new
       end do
       if(.not.valid)then
          invalid=invalid+1
          cycle
       end if
       octs=octs+1
       average_relative_wave=cmplx(0.0d0,0.0d0,dp)
       actual_rho=0.0d0
       do child=1,twotondim
          cell=ICELL_OF(ig,child)
          angle=child_action(child)/hbar_code
          psi_re(cell)=sqrt(child_rho(child))*cos(angle)
          psi_im(cell)=sqrt(child_rho(child))*sin(angle)
          actual_rho=actual_rho+psi_re(cell)**2+psi_im(cell)**2
          angle=(child_action(child)-action_parent)/hbar_code
          average_relative_wave=average_relative_wave+sqrt(child_rho(child))*cmplx(cos(angle),sin(angle),dp)
       end do
       mass_loc=mass_loc+(actual_rho-twotondim*rho_parent)*dv
       error(1)=max(error(1),abs(actual_rho/twotondim-rho_parent))
       error(2)=max(error(2),maxval(abs(child_action-action_parent))/hbar_code)
       error(3)=max(error(3),abs(atan2(aimag(average_relative_wave),real(average_relative_wave,dp))))
    end do
    call MPI_ALLREDUCE(invalid,global_invalid,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
    call MPI_ALLREDUCE(octs,global_octs,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
    call MPI_ALLREDUCE(remote,global_remote,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
    call MPI_ALLREDUCE(error,global_error,3,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,info)
    if(global_invalid/=0.or.global_octs==0.or.global_error(1)>5.0d-14)then
       if(myid==1)write(*,*)'ERROR: distributed HJM fine seed reconstruction failed',global_invalid,global_octs,global_error
       call clean_stop
    end if
    if(myid==1)write(*,'(A,1X,3(I0,1X),3(ES25.16E3,1X))') 'RAR_FDM_HJM_SEED_PROLONGATION_V1', &
         fdm_hjm_seed_prolongation,global_octs,global_remote,global_error
  end subroutine prolong_hjm_seed

  integer function slab_owner(i3,s0,l0,np)
    integer,intent(in)::i3,np
    integer,intent(in)::s0(np),l0(np)
    integer::r
    slab_owner = np-1
    do r=1,np
       if(i3-1>=s0(r) .and. i3-1<s0(r)+l0(r))then
          slab_owner = r-1
          return
       end if
    end do
  end function slab_owner
end subroutine fdm_init_psi_distributed
!################################################################
! Distributed velocity-potential FFT (FFTW-MPI slabs along i3).
! Fills theta_slab(0:locsize-1) = phi_v/hbar_code on the local slab.
! Logical FFT dims (ng3,ng2,ng1): i1 contiguous (last), i3 distributed (first).
!   phi_v(k) = (i*dx_loc/denom)*[Sx*Vx + Sy*Vy + Sz*Vz]
!   Sx=sin(2pi K1/ng1) (x-vel, last axis), Sz=sin(2pi K3/ng3) (z-vel, first axis)
!   denom = 2(cosK1+cosK2+cosK3-3),  k=0 -> 0
!################################################################
subroutine fdm_init_phase_fft_dist(ng1,ng2,ng3,loc_n0,start0,alloc_local, &
     dx_loc,theta_slab,locsize)
  use amr_commons
  use fdm_commons
  use iso_c_binding
  implicit none
  include 'mpif.h'
  include 'fftw3-mpi.f03'
  integer,intent(in)::ng1,ng2,ng3
  integer(C_INTPTR_T),intent(in)::loc_n0,start0,alloc_local
  real(dp),intent(in)::dx_loc
  integer(i8b),intent(in)::locsize
  real(dp),intent(out)::theta_slab(0:locsize-1)

  integer(i8b)::N_total,lidx
  integer::i1,i2,i3,ivar,zl,info,al,b,c,start0_i,loc_n0_i
  integer::K1,K3
  real(dp)::twopi,Sx,Sy,Sz,denom,Xr,Xi,fac,vscale
  real(kind=4),allocatable::plane(:,:)
  type(C_PTR)::pvx,pvy,pvz,plan_fwd,plan_bwd
  complex(C_DOUBLE_COMPLEX),pointer::cvx(:),cvy(:),cvz(:),cv(:)
  character(LEN=256)::filename
  logical::ok

  twopi = 2.0d0*acos(-1.0d0)
  N_total = int(ng1,i8b)*int(ng2,i8b)*int(ng3,i8b)
  start0_i = int(start0); loc_n0_i = int(loc_n0)
  vscale = dfact(levelmin)*vfact(1)*dx_loc/dxini(levelmin)/vfact(levelmin)

  pvx = fftw_alloc_complex(alloc_local); call c_f_pointer(pvx,cvx,[int(alloc_local)])
  pvy = fftw_alloc_complex(alloc_local); call c_f_pointer(pvy,cvy,[int(alloc_local)])
  pvz = fftw_alloc_complex(alloc_local); call c_f_pointer(pvz,cvz,[int(alloc_local)])

  plan_fwd = fftw_mpi_plan_dft_3d( &
       int(ng3,C_INTPTR_T),int(ng2,C_INTPTR_T),int(ng1,C_INTPTR_T), &
       cvx,cvx,MPI_COMM_WORLD,FFTW_FORWARD,FFTW_ESTIMATE)
  plan_bwd = fftw_mpi_plan_dft_3d( &
       int(ng3,C_INTPTR_T),int(ng2,C_INTPTR_T),int(ng1,C_INTPTR_T), &
       cvx,cvx,MPI_COMM_WORLD,FFTW_BACKWARD,FFTW_ESTIMATE)

  allocate(plane(1:ng1,1:ng2))

  ! ---- Read each velocity component into its slab buffer ----
  do ivar=1,3
     if(ivar==1)then; cv=>cvx; filename=TRIM(initfile(levelmin))//'/ic_velcx'; end if
     if(ivar==2)then; cv=>cvy; filename=TRIM(initfile(levelmin))//'/ic_velcy'; end if
     if(ivar==3)then; cv=>cvz; filename=TRIM(initfile(levelmin))//'/ic_velcz'; end if
     cv = (0.0d0,0.0d0)
     INQUIRE(file=filename,exist=ok)
     if(.not.ok)then
        if(myid==1)write(*,*)' FDM WARNING: velocity IC missing '//TRIM(filename)//' -> treated as 0'
        cycle
     end if
     if(myid==1)write(*,*)' FDM: reading velocity IC '//TRIM(filename)
     if(myid==1)then
        open(11,file=filename,form='unformatted')
        rewind 11
        read(11) ! skip header
     end if
     do i3=1,ng3
        if(myid==1)then
           read(11) ((plane(i1,i2),i1=1,ng1),i2=1,ng2)
        else
           plane = 0.0
        end if
        call MPI_BCAST(plane,ng1*ng2,MPI_REAL,0,MPI_COMM_WORLD,info)
        if(i3-1>=start0_i .and. i3-1<start0_i+loc_n0_i)then
           zl = i3-1-start0_i
           do i2=1,ng2
              do i1=1,ng1
                 lidx = int(zl,i8b)*int(ng2,i8b)*int(ng1,i8b) &
                      + int(i2-1,i8b)*int(ng1,i8b) + int(i1-1,i8b)
                 cv(lidx+1) = cmplx(vscale*dble(plane(i1,i2)),0.0d0,C_DOUBLE_COMPLEX)
              end do
           end do
        end if
     end do
     if(myid==1)close(11)
  end do

  ! ---- Forward FFTs (in-place, new-array execute) ----
  call fftw_mpi_execute_dft(plan_fwd,cvx,cvx)
  call fftw_mpi_execute_dft(plan_fwd,cvy,cvy)
  call fftw_mpi_execute_dft(plan_fwd,cvz,cvz)

  ! ---- Combine: phih = (i*dx/denom)(Sx Vx + Sy Vy + Sz Vz) into cvx ----
  ! Local spectrum (non-transposed): first axis K3 = start0+al (z-vel),
  ! middle K2 = b (y-vel), last K1 = c (x-vel).
  do al=0,loc_n0_i-1
     K3 = start0_i + al
     Sz = sin(twopi*dble(K3)/dble(ng3))
     do b=0,ng2-1
        Sy = sin(twopi*dble(b)/dble(ng2))
        do c=0,ng1-1
           K1 = c
           Sx = sin(twopi*dble(K1)/dble(ng1))
           lidx = int(al,i8b)*int(ng2,i8b)*int(ng1,i8b) &
                + int(b,i8b)*int(ng1,i8b) + int(c,i8b)
           denom = 2.0d0*( cos(twopi*dble(c)/dble(ng1)) &
                         + cos(twopi*dble(b)/dble(ng2)) &
                         + cos(twopi*dble(K3)/dble(ng3)) - 3.0d0 )
           if(abs(denom) < 1.0d-30)then
              cvx(lidx+1) = (0.0d0,0.0d0)
           else
              Xr = Sx*dble(cvx(lidx+1)) + Sy*dble(cvy(lidx+1)) + Sz*dble(cvz(lidx+1))
              Xi = Sx*aimag(cvx(lidx+1)) + Sy*aimag(cvy(lidx+1)) + Sz*aimag(cvz(lidx+1))
              fac = dx_loc/denom
              cvx(lidx+1) = cmplx(-fac*Xi, fac*Xr, C_DOUBLE_COMPLEX)
           end if
        end do
     end do
  end do

  ! ---- Inverse FFT, normalize, theta = phi_v/hbar (v_code = hbar*grad theta) ----
  call fftw_mpi_execute_dft(plan_bwd,cvx,cvx)
  do lidx=0,locsize-1
     theta_slab(lidx) = dble(cvx(lidx+1))/(hbar_code*dble(N_total))
  end do

  deallocate(plane)
  call fftw_destroy_plan(plan_fwd)
  call fftw_destroy_plan(plan_bwd)
  call fftw_free(pvx); call fftw_free(pvy); call fftw_free(pvz)

end subroutine fdm_init_phase_fft_dist
#endif
#ifdef USE_FFTW
!################################################################
! Solve the velocity potential phi_v (nabla phi_v = v_code) on the
! periodic base grid by FFT, return theta = phi_v/hbar_code.
! Serial: executed on rank 1 only over the full ng1*ng2*ng3 grid.
!   phi_v(k) = (i*dx_loc/denom) * [Sx*Vx + Sy*Vy + Sz*Vz]
!   Sd = sin(2pi Kd/Nd),  denom = 2(cosKx+cosKy+cosKz-3),  k=0 -> 0
!################################################################
subroutine fdm_init_phase_fft(ng1,ng2,ng3,N_total,dx_loc,theta_3d)
  use amr_commons
  use fdm_commons
  use iso_c_binding
  implicit none
  include 'fftw3.f03'
  integer,intent(in)::ng1,ng2,ng3
  integer(i8b),intent(in)::N_total
  real(dp),intent(in)::dx_loc
  real(dp),intent(inout)::theta_3d(1:N_total)

  integer(i8b)::N_complex,idx,idx_c
  integer::i1,i2,i3,ivar,Kx,Ky,Kz
  real(dp)::twopi,Sx,Sy,Sz,denom,Xr,Xi,fac,vscale,fmin,fmax
  real(kind=4),allocatable::plane(:,:)
  real(dp),allocatable::vx(:),vy(:),vz(:),phi_v(:)
  complex(C_DOUBLE_COMPLEX),allocatable::vxh(:),vyh(:),vzh(:),phih(:)
  type(C_PTR)::plan_x,plan_y,plan_z,plan_bwd
  character(LEN=256)::filename
  logical::ok

  twopi = 2.0d0*acos(-1.0d0)
  N_complex = int(ng1/2+1,i8b)*int(ng2,i8b)*int(ng3,i8b)

  allocate(vx(1:N_total),vy(1:N_total),vz(1:N_total),phi_v(1:N_total))
  allocate(vxh(1:N_complex),vyh(1:N_complex),vzh(1:N_complex),phih(1:N_complex))
  allocate(plane(1:ng1,1:ng2))
  vx=0.0d0; vy=0.0d0; vz=0.0d0

  ! Velocity rescale to code units (identical to init_flow_fine, level=levelmin)
  vscale = dfact(levelmin)*vfact(1)*dx_loc/dxini(levelmin)/vfact(levelmin)

  do ivar=1,3
     if(ivar==1) filename = TRIM(initfile(levelmin))//'/ic_velcx'
     if(ivar==2) filename = TRIM(initfile(levelmin))//'/ic_velcy'
     if(ivar==3) filename = TRIM(initfile(levelmin))//'/ic_velcz'
     INQUIRE(file=filename,exist=ok)
     if(.not.ok)then
        write(*,*)' FDM WARNING: velocity IC missing '//TRIM(filename)//' -> treated as 0'
        cycle
     end if
     write(*,*)' FDM: reading velocity IC '//TRIM(filename)
     open(11,file=filename,form='unformatted')
     rewind 11
     read(11) ! skip header
     do i3=1,ng3
        read(11) ((plane(i1,i2),i1=1,ng1),i2=1,ng2)
        do i2=1,ng2
           do i1=1,ng1
              idx = int(i1,i8b)+int(i2-1,i8b)*int(ng1,i8b) &
                   +int(i3-1,i8b)*int(ng1,i8b)*int(ng2,i8b)
              if(ivar==1) vx(idx) = vscale*dble(plane(i1,i2))
              if(ivar==2) vy(idx) = vscale*dble(plane(i1,i2))
              if(ivar==3) vz(idx) = vscale*dble(plane(i1,i2))
           end do
        end do
     end do
     close(11)
  end do

  ! Forward R2C transforms
  call dfftw_plan_dft_r2c_3d(plan_x, ng1, ng2, ng3, vx, vxh, FFTW_ESTIMATE)
  call dfftw_execute_dft_r2c(plan_x, vx, vxh)
  call dfftw_destroy_plan(plan_x)
  call dfftw_plan_dft_r2c_3d(plan_y, ng1, ng2, ng3, vy, vyh, FFTW_ESTIMATE)
  call dfftw_execute_dft_r2c(plan_y, vy, vyh)
  call dfftw_destroy_plan(plan_y)
  call dfftw_plan_dft_r2c_3d(plan_z, ng1, ng2, ng3, vz, vzh, FFTW_ESTIMATE)
  call dfftw_execute_dft_r2c(plan_z, vz, vzh)
  call dfftw_destroy_plan(plan_z)

  ! phi_v(k) = (i*dx_loc/denom) * (Sx*Vx + Sy*Vy + Sz*Vz)
  do Kz=0,ng3-1
     do Ky=0,ng2-1
        do Kx=0,ng1/2
           idx_c = int(Kx+1,i8b)+int(Ky,i8b)*int(ng1/2+1,i8b) &
                +int(Kz,i8b)*int(ng1/2+1,i8b)*int(ng2,i8b)
           denom = 2.0d0*( cos(twopi*dble(Kx)/dble(ng1)) &
                         + cos(twopi*dble(Ky)/dble(ng2)) &
                         + cos(twopi*dble(Kz)/dble(ng3)) - 3.0d0 )
           if(abs(denom) < 1.0d-30)then
              phih(idx_c) = cmplx(0.0d0,0.0d0,C_DOUBLE_COMPLEX)
           else
              Sx = sin(twopi*dble(Kx)/dble(ng1))
              Sy = sin(twopi*dble(Ky)/dble(ng2))
              Sz = sin(twopi*dble(Kz)/dble(ng3))
              Xr = Sx*dble(vxh(idx_c)) + Sy*dble(vyh(idx_c)) + Sz*dble(vzh(idx_c))
              Xi = Sx*aimag(vxh(idx_c)) + Sy*aimag(vyh(idx_c)) + Sz*aimag(vzh(idx_c))
              fac = dx_loc/denom
              ! multiply (Xr+iXi) by i*fac -> (-fac*Xi) + i(fac*Xr)
              phih(idx_c) = cmplx(-fac*Xi, fac*Xr, C_DOUBLE_COMPLEX)
           end if
        end do
     end do
  end do

  ! Inverse C2R, normalize, theta = phi_v/hbar_code (v_code = hbar*grad theta)
  call dfftw_plan_dft_c2r_3d(plan_bwd, ng1, ng2, ng3, phih, phi_v, FFTW_ESTIMATE)
  call dfftw_execute_dft_c2r(plan_bwd, phih, phi_v)
  call dfftw_destroy_plan(plan_bwd)

  fmin=1.0d30; fmax=-1.0d30
  do idx=1,N_total
     phi_v(idx) = phi_v(idx)/dble(N_total)
     theta_3d(idx) = phi_v(idx)/hbar_code
     if(theta_3d(idx)<fmin) fmin=theta_3d(idx)
     if(theta_3d(idx)>fmax) fmax=theta_3d(idx)
  end do
  write(*,'(A,2ES12.4)') ' FDM: initial phase theta range [min,max] = ', fmin, fmax

  deallocate(vx,vy,vz,phi_v,vxh,vyh,vzh,phih,plane)

end subroutine fdm_init_phase_fft
#endif
!################################################################
!################################################################
! Phase 4: AMR prolongation for psi (mass-conserving)
! Called by make_grid_fine for exactly the grids just created at ilevel.
! Trilinear interpolation + renormalization to preserve |psi|^2 integral
!################################################################
subroutine fdm_prolong_grids(ilevel,ind_grid_new,ngrid_new)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel
  integer,intent(in)::ngrid_new
  integer,dimension(1:nvector),intent(in)::ind_grid_new

  integer::inew,igrid,icell_coarse,ind_child,icell_child
  integer::igrid_p,ind_p,ival,idim,icL,icR,ix,iy,iz
  real(dp)::psi_re_c,psi_im_c
  real(dp)::grad_re(3),grad_im(3)
  real(dp)::sx(3)
  real(dp)::rho_c,S_c,rho_L,rho_R,S_L,S_R
  real(dp)::grad_rho(3),grad_S(3)
  real(dp)::rho_child,S_child,amp_child,theta_child,dS
  real(dp)::pi_h,twopi_h
  real(dp)::rho_parent,sum_rho_child,renorm
  logical::use_rhoS,child_is_wave
#ifdef FDMDEBUG
  integer::nclip_debug
  real(dp)::max_scale_debug
#endif

  if(.not.use_fdm) return
  if(ilevel <= levelmin) return

  ! use_rhoS: the PARENT level (ilevel-1) is a fluid level holding (rho,S)
  use_rhoS = (fdm_use_hjm .and. ilevel-1 < fdm_first_wave_level)
  child_is_wave = (.not.fdm_use_hjm) .or. (ilevel >= fdm_first_wave_level)
  pi_h = 3.14159265358979d0 * hbar_code
  twopi_h = 2.0d0 * pi_h
#ifdef FDMDEBUG
  nclip_debug = 0
  max_scale_debug = 0.0d0
#endif

  do inew=1,ngrid_new
     igrid = ind_grid_new(inew)
     icell_coarse = father(igrid)
     if(icell_coarse <= 0) cycle
     ! Remote and physical-boundary copies are filled by the normal virtual
     ! exchange/boundary path.  Only locally owned children enter the leaf
     ! mass and must be initialized here.
     if(cpu_map(icell_coarse) /= myid) cycle

     psi_re_c = psi_re(icell_coarse)
     psi_im_c = psi_im(icell_coarse)

     ival = icell_coarse
     ind_p = ICHILD_OF(ival)
     igrid_p = IGRID_OF(ival)

     if(use_rhoS) then
        ! Parent is a fluid level: psi_re=rho, psi_im=S (unwrapped) — read
        ! directly, no atan2. Plain S differences are exact.
        rho_c = psi_re_c
        S_c = psi_im_c

        ! A negative parent density cannot be prolonged into positive children
        ! while preserving mass.  Fail here instead of silently turning a
        ! corrupted parent into a finite child patch.
        if(rho_c < 0.0d0) then
           write(*,'(A,I8,A,I4,A,I12,A,ES20.12)') &
                ' FATAL FDM prolong: rank=',myid,' level=',ilevel, &
                ' grid=',igrid,' parent rho=',rho_c
           call clean_stop
        end if

        do idim=1,ndim
           call fdm_neighbor_cell(igrid_p, ilevel-1, ind_p, idim, 1, icL)
           call fdm_neighbor_cell(igrid_p, ilevel-1, ind_p, idim, 2, icR)

           if(icL > 0) then
              rho_L = psi_re(icL); S_L = psi_im(icL)
           else
              rho_L = rho_c; S_L = S_c
           end if
           if(icR > 0) then
              rho_R = psi_re(icR); S_R = psi_im(icR)
           else
              rho_R = rho_c; S_R = S_c
           end if

           if(icL > 0 .and. icR > 0) then
              grad_rho(idim) = (rho_R - rho_L) * 0.5d0
              grad_S(idim) = (S_R - S_L) * 0.5d0
           else if(icR > 0) then
              grad_rho(idim) = rho_R - rho_c
              grad_S(idim) = S_R - S_c
           else if(icL > 0) then
              grad_rho(idim) = rho_c - rho_L
              grad_S(idim) = S_c - S_L
           else
              grad_rho(idim) = 0.0d0
              grad_S(idim) = 0.0d0
           end if
        end do

        sum_rho_child = 0.0d0
        do ind_child=1,twotondim
           icell_child = ICELL_OF(igrid,ind_child)
           ix = ibits(ind_child-1, 0, 1)
           iy = ibits(ind_child-1, 1, 1)
           iz = ibits(ind_child-1, 2, 1)
           sx(1) = dble(2*ix - 1)
           sx(2) = dble(2*iy - 1)
           sx(3) = dble(2*iz - 1)
           rho_child = rho_c + 0.25d0 * &
                (sx(1)*grad_rho(1) + sx(2)*grad_rho(2) + sx(3)*grad_rho(3))
           S_child = S_c + 0.25d0 * &
                (sx(1)*grad_S(1) + sx(2)*grad_S(2) + sx(3)*grad_S(3))
           ! The centred slope can undershoot in a steep or nearly empty
           ! parent.  Clipping is required by the HJM density solver, but
           ! clipping alone injects mass whenever a child is lifted to the
           ! floor.  Accumulate the clipped patch and renormalize it below.
#ifdef FDMDEBUG
           if(rho_child < 1.0d-15) nclip_debug = nclip_debug + 1
#endif
           if(rho_child < 1.0d-15) rho_child = 1.0d-15
           sum_rho_child = sum_rho_child + rho_child
           if(child_is_wave) then
              ! Fluid -> wave boundary: convert to psi
              amp_child = sqrt(rho_child)
              theta_child = S_child / hbar_code
              psi_re(icell_child) = amp_child * cos(theta_child)
              psi_im(icell_child) = amp_child * sin(theta_child)
           else
              ! Fluid -> fluid: store (rho, S) directly
              psi_re(icell_child) = rho_child
              psi_im(icell_child) = S_child
           end if
        end do

        ! Preserve the parent integral exactly after positivity clipping:
        ! sum(rho_child) = 2^ndim * rho_parent.  A single positive factor
        ! retains the interpolated shape and positivity.  At a fluid->wave
        ! seam the factor acts on the amplitude, whereas a fluid child stores
        ! rho directly in psi_re.
        if(sum_rho_child > 0.0d0) then
           renorm = dble(twotondim) * rho_c / sum_rho_child
#ifdef FDMDEBUG
           max_scale_debug = max(max_scale_debug,abs(renorm-1.0d0))
#endif
           if(child_is_wave) renorm = sqrt(max(0.0d0,renorm))
           do ind_child=1,twotondim
              icell_child = ICELL_OF(igrid,ind_child)
              psi_re(icell_child) = psi_re(icell_child) * renorm
              if(child_is_wave) psi_im(icell_child) = psi_im(icell_child) * renorm
           end do
        end if
     else
        ! Standard (Re, Im) interpolation for wave levels
        do idim=1,ndim
           call fdm_neighbor_cell(igrid_p, ilevel-1, ind_p, idim, 1, icL)
           call fdm_neighbor_cell(igrid_p, ilevel-1, ind_p, idim, 2, icR)
           if(icL > 0 .and. icR > 0) then
              grad_re(idim) = (psi_re(icR) - psi_re(icL)) * 0.5d0
              grad_im(idim) = (psi_im(icR) - psi_im(icL)) * 0.5d0
           else if(icR > 0) then
              grad_re(idim) = psi_re(icR) - psi_re_c
              grad_im(idim) = psi_im(icR) - psi_im_c
           else if(icL > 0) then
              grad_re(idim) = psi_re_c - psi_re(icL)
              grad_im(idim) = psi_im_c - psi_im(icL)
           else
              grad_re(idim) = 0.0d0
              grad_im(idim) = 0.0d0
           end if
        end do

        do ind_child=1,twotondim
           icell_child = ICELL_OF(igrid,ind_child)
           ix = ibits(ind_child-1, 0, 1)
           iy = ibits(ind_child-1, 1, 1)
           iz = ibits(ind_child-1, 2, 1)
           sx(1) = dble(2*ix - 1)
           sx(2) = dble(2*iy - 1)
           sx(3) = dble(2*iz - 1)
           psi_re(icell_child) = psi_re_c + 0.25d0 * &
                (sx(1)*grad_re(1) + sx(2)*grad_re(2) + sx(3)*grad_re(3))
           psi_im(icell_child) = psi_im_c + 0.25d0 * &
                (sx(1)*grad_im(1) + sx(2)*grad_im(2) + sx(3)*grad_im(3))
        end do
        ! Renormalize to conserve mass: Σ|ψ_child|² = 8|ψ_parent|²
        rho_parent = psi_re_c**2 + psi_im_c**2
        sum_rho_child = 0.0d0
        do ind_child=1,twotondim
           icell_child = ICELL_OF(igrid,ind_child)
           sum_rho_child = sum_rho_child + &
                psi_re(icell_child)**2 + psi_im(icell_child)**2
        end do
        if(sum_rho_child > 0.0d0) then
           renorm = sqrt(8.0d0 * rho_parent / sum_rho_child)
           do ind_child=1,twotondim
              icell_child = ICELL_OF(igrid,ind_child)
              psi_re(icell_child) = psi_re(icell_child) * renorm
              psi_im(icell_child) = psi_im(icell_child) * renorm
           end do
        end if
     end if

  end do

#ifdef FDMDEBUG
  if(nclip_debug > 0) then
     write(*,'(A,I8,A,I4,A,I10,A,ES12.4)') &
          ' FDM_PROLONG_POSFIX rank=',myid,' level=',ilevel, &
          ' clipped=',nclip_debug,' max_density_scale_delta=',max_scale_debug
  end if
#endif

end subroutine fdm_prolong_grids
!################################################################
!################################################################
! Lightweight CFL check for HJM fluid levels.
! Computes max |nabla theta| and returns the advection CFL dt.
! Used to prevent CFL violation when newly refined levels inherit
! the parent's (too large) dt.
!################################################################
subroutine fdm_hjm_local_cfl(ilevel, dt_cfl)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer,intent(in)::ilevel
  real(dp),intent(out)::dt_cfl

  integer::igrid,ind,icell,idim,icp,icm,nx_loc,info
  real(dp)::dx,scale,dx_loc,inv2dx,rho2
  real(dp)::dre,dim_val,dth,dth2,dth2_loc,dth2_glob
  logical::is_fluid

  dx = 0.5d0**ilevel
  nx_loc = icoarse_max - icoarse_min + 1
  scale = boxlen / dble(nx_loc)
  dx_loc = dx * scale
  inv2dx = 0.5d0 / dx_loc
  is_fluid = (fdm_use_hjm .and. ilevel < fdm_first_wave_level)

  call make_virtual_fine_dp(psi_re(1), ilevel)
  call make_virtual_fine_dp(psi_im(1), ilevel)

  dth2_loc = 0.0d0
  do ind=1,twotondim
     igrid = headl(myid, ilevel)
     do while(igrid > 0)
        icell = ICELL_OF(igrid,ind)
        if(son(icell) == 0) then
           if(is_fluid) then
              rho2 = max(psi_re(icell),0.0d0)
           else
              rho2 = psi_re(icell)**2 + psi_im(icell)**2
           end if
           if(rho2 > 1.0d-16) then
              dth2 = 0.0d0
              do idim=1,ndim
                 call fdm_neighbor_cell(igrid, ilevel, ind, idim, 2, icp)
                 call fdm_neighbor_cell(igrid, ilevel, ind, idim, 1, icm)
                 if(icp > 0 .and. icm > 0) then
                    if(is_fluid) then
                       dth = (psi_im(icp) - psi_im(icm)) * inv2dx / hbar_code
                    else
                       dre = (psi_re(icp) - psi_re(icm)) * inv2dx
                       dim_val = (psi_im(icp) - psi_im(icm)) * inv2dx
                       dth = (psi_re(icell)*dim_val - psi_im(icell)*dre) / rho2
                    end if
                    dth2 = dth2 + dth*dth
                 end if
              end do
              if(dth2 > dth2_loc) dth2_loc = dth2
           end if
        end if
        igrid = next(igrid)
     end do
  end do

#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(dth2_loc, dth2_glob, 1, MPI_DOUBLE_PRECISION, &
       MPI_MAX, MPI_COMM_WORLD, info)
#else
  dth2_glob = dth2_loc
#endif

  if(dth2_glob > 0.0d0) then
     dt_cfl = fdm_courant * dx_loc / (hbar_code * sqrt(dth2_glob))
  else
     dt_cfl = 1.0d30
  end if

end subroutine fdm_hjm_local_cfl
!################################################################
!################################################################
! Phase 4: AMR restriction for psi (mass-conserving)
! Average children to parent cell when derefinement occurs
!################################################################
subroutine fdm_restrict(ilevel)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel

  integer::igrid,ind,i,icell,igrid_child
  integer::ind_child,icell_child
  real(dp)::sum_re,sum_im,rho_avg,S_avg,S_old,twopi_h,amp2,sfac
  logical::parent_fluid,child_fluid

  if(.not.use_fdm) return
  if(ilevel < levelmin) return

  parent_fluid = (fdm_use_hjm .and. ilevel   < fdm_first_wave_level)
  child_fluid  = (fdm_use_hjm .and. ilevel+1 < fdm_first_wave_level)
  twopi_h = 2.0d0 * 3.14159265358979d0 * hbar_code

  ! For each cell at ilevel that has children (son /= 0),
  ! average the children back to parent.
  ! fluid->fluid: plain (rho,S) average.  wave->wave: plain psi average.
  ! wave child -> fluid parent: rho = <|psi|^2>, S = hbar*atan2(<psi>)
  ! rebased onto the parent's previous unwrapped S by continuity.
!$omp parallel do collapse(2) &
!$omp& private(igrid,icell,igrid_child,ind_child,icell_child, &
!$omp& sum_re,sum_im,rho_avg,S_avg,S_old,amp2,sfac) schedule(static)
  do ind=1,twotondim
     do i=1,active(ilevel)%ngrid
        igrid = active(ilevel)%igrid(i)
        icell = ICELL_OF(igrid,ind)
        igrid_child = son(icell)
        if(igrid_child > 0) then
           sum_re = 0.0d0
           sum_im = 0.0d0
           rho_avg = 0.0d0
           do ind_child=1,twotondim
              icell_child = ICELL_OF(igrid_child,ind_child)
              sum_re = sum_re + psi_re(icell_child)
              sum_im = sum_im + psi_im(icell_child)
              if(.not.child_fluid) then
                 rho_avg = rho_avg + psi_re(icell_child)**2 + psi_im(icell_child)**2
              end if
           end do
           if(parent_fluid .and. .not.child_fluid) then
              rho_avg = rho_avg / dble(twotondim)
              S_avg = hbar_code * atan2(sum_im, sum_re)
              S_old = psi_im(icell)
              S_avg = S_avg + twopi_h * nint((S_old - S_avg)/twopi_h)
              psi_re(icell) = rho_avg
              psi_im(icell) = S_avg
           else if(.not.child_fluid) then
              ! wave->wave: plain complex averaging DESTROYS mass under
              ! interference (|<psi>|^2 <= <|psi|^2>, Cauchy-Schwarz).
              ! Conserve mass: amplitude from <|psi|^2>, phase from <psi>.
              rho_avg = rho_avg / dble(twotondim)
              amp2 = (sum_re**2 + sum_im**2)
              if(amp2 > 0.0d0) then
                 sfac = sqrt(rho_avg / amp2)
                 psi_re(icell) = sum_re * sfac
                 psi_im(icell) = sum_im * sfac
              else
                 ! perfect phase cancellation: keep mass, arbitrary phase
                 psi_re(icell) = sqrt(rho_avg)
                 psi_im(icell) = 0.0d0
              end if
           else
              ! fluid->fluid: (rho, S) average is linear and conservative
              psi_re(icell) = sum_re / dble(twotondim)
              psi_im(icell) = sum_im / dble(twotondim)
           end if
        end if
     end do
  end do
!$omp end parallel do

end subroutine fdm_restrict
!################################################################
!################################################################
! Phase 5: de Broglie wavelength refinement criterion
! Flag cells where lambda_dB < fdm_nrefine_dB * dx for refinement
!################################################################
subroutine fdm_refine_flag(ilevel)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel

  integer::igrid,ind,icell,idim,inbor,icell_nbor
  real(dp)::dx,scale,dx_loc,grad2,psi2,lambda_dB
  real(dp)::dpsi_re,dpsi_im
  integer::nx_loc

  if(.not.use_fdm) return
  if(hbar_code <= 0.0d0) return
  ! Without HJM: only flag at levelmin (prolongated levels have parent
  ! gradients causing runaway cascade).
  ! With HJM: flag at wave levels (>= fdm_first_wave_level) where psi
  ! is actually evolved by the Schrodinger solver; skip fluid levels
  ! (handled by fdm_madelung_refine_flag).
  if(fdm_use_hjm) then
     if(ilevel < fdm_first_wave_level) return
  else
     if(ilevel > levelmin) return
  end if

  dx = 0.5d0**ilevel
  nx_loc = icoarse_max - icoarse_min + 1
  scale = boxlen / dble(nx_loc)
  dx_loc = dx * scale

  do ind=1,twotondim
     igrid = headl(myid, ilevel)
     do while(igrid > 0)
        icell = ICELL_OF(igrid,ind)
        if(son(icell) > 0) then
           flag1(icell) = 1
        else
           psi2 = psi_re(icell)**2 + psi_im(icell)**2
           if(psi2 > 1.0d-30 .and. psi2 >= fdm_refine_rho_min) then
              grad2 = 0.0d0
              do idim=1,ndim
                 call fdm_neighbor_cell(igrid, ilevel, ind, idim, 2, icell_nbor)
                 if(icell_nbor > 0) then
                    dpsi_re = psi_re(icell_nbor) - psi_re(icell)
                    dpsi_im = psi_im(icell_nbor) - psi_im(icell)
                 else
                    dpsi_re = 0.0d0; dpsi_im = 0.0d0
                 end if
                 grad2 = grad2 + dpsi_re**2 + dpsi_im**2
              end do
              grad2 = grad2 / (dx_loc**2)
              if(grad2 > 0.0d0) then
                 lambda_dB = 2.0d0*acos(-1.0d0) * sqrt(psi2) / sqrt(grad2)
                 if(lambda_dB / dx_loc < dble(fdm_nrefine_dB)) then
                    flag1(icell) = 1
                 end if
              end if
           end if
        end if
        igrid = next(igrid)
     end do
  end do

end subroutine fdm_refine_flag
!################################################################
!################################################################
! Phase 7: FDM diagnostics — total mass and min lambda_dB
! Called from adaptive_loop
!################################################################
subroutine fdm_diagnostics()
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel,igrid,ind,icell,info
  real(dp)::mass_loc,mass_glob,rho_max_loc,rho_max_glob
  real(dp)::psi2,vol

  if(.not.use_fdm) return

  mass_loc = 0.0d0
  rho_max_loc = 0.0d0

  do ilevel=levelmin,nlevelmax
     vol = (0.5d0**ilevel * boxlen/dble(icoarse_max-icoarse_min+1))**3
     do ind=1,twotondim
        igrid = headl(myid, ilevel)
        do while(igrid > 0)
           icell = ICELL_OF(igrid,ind)
           if(son(icell) == 0) then
              if(fdm_use_hjm .and. ilevel < fdm_first_wave_level) then
                 psi2 = psi_re(icell)          ! fluid level: psi_re = rho
              else
                 psi2 = psi_re(icell)**2 + psi_im(icell)**2
              end if
              mass_loc = mass_loc + psi2 * vol
              if(psi2 > rho_max_loc) rho_max_loc = psi2
           end if
           igrid = next(igrid)
        end do
     end do
  end do

#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(mass_loc, mass_glob, 1, MPI_DOUBLE_PRECISION, &
       MPI_SUM, MPI_COMM_WORLD, info)
  call MPI_ALLREDUCE(rho_max_loc, rho_max_glob, 1, MPI_DOUBLE_PRECISION, &
       MPI_MAX, MPI_COMM_WORLD, info)
#else
  mass_glob = mass_loc
  rho_max_glob = rho_max_loc
#endif

  if(myid==1) then
     write(*,'(A,ES20.12,A,ES12.4)') &
          ' FDM: M_tot=', mass_glob, '  rho_max=', rho_max_glob
  end if

end subroutine fdm_diagnostics
!################################################################
!################################################################
! Per-operation mass check for debugging mass conservation.
! Prints total mass and per-level breakdown.
! label: short tag identifying the checkpoint location.
!################################################################
subroutine fdm_mass_check(label,refine_level)
  use amr_commons
  use poisson_commons
  use fdm_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  character(len=*),intent(in)::label
  integer,intent(in)::refine_level
  integer::ilevel,igrid,ind,icell,info
  real(dp)::mass_loc(levelmin:nlevelmax),mass_glob(levelmin:nlevelmax)
  real(dp)::psi2,vol,total

  mass_loc = 0.0d0

  do ilevel=levelmin,nlevelmax
     vol = (0.5d0**ilevel * boxlen/dble(icoarse_max-icoarse_min+1))**3
     do ind=1,twotondim
        igrid = headl(myid, ilevel)
        do while(igrid > 0)
           icell = ICELL_OF(igrid,ind)
           if(son(icell) == 0) then
              if(fdm_use_hjm .and. ilevel < fdm_first_wave_level) then
                 psi2 = psi_re(icell)          ! fluid level: psi_re = rho
              else
                 psi2 = psi_re(icell)**2 + psi_im(icell)**2
              end if
              mass_loc(ilevel) = mass_loc(ilevel) + psi2 * vol
           end if
           igrid = next(igrid)
        end do
     end do
  end do

#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(mass_loc, mass_glob, nlevelmax-levelmin+1, &
       MPI_DOUBLE_PRECISION, &
       MPI_SUM, MPI_COMM_WORLD, info)
#else
  mass_glob = mass_loc
#endif

  total = sum(mass_glob)
  if(myid==1) then
     write(*,'(A,A16,A,I3,A,ES20.12,100(A,I2,A,ES14.6))') &
          ' MCHK:', label, ' parent=', refine_level, ' total=', total, &
          (' L',ilevel,'=',mass_glob(ilevel),ilevel=levelmin,nlevelmax)
  end if

end subroutine fdm_mass_check
