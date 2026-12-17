!###########################################################
! Module for scatter buffer (always compiled, no #ifdef)
!###########################################################
module hydro_scatter_commons
  use amr_parameters, only: dp
  implicit none
  integer, parameter :: SBUF_INIT_CAP = 65536

  type scatter_buf_t
     integer :: count = 0
     integer :: capacity = 0
     integer, allocatable :: icell(:)
     real(dp), allocatable :: dunew(:,:)
     real(dp), allocatable :: ddivu(:)
     real(dp), allocatable :: denew(:)
  end type scatter_buf_t

contains

  subroutine scatter_buf_init(buf, cap, nv)
    type(scatter_buf_t), intent(inout) :: buf
    integer, intent(in) :: cap, nv
    buf%count = 0
    buf%capacity = cap
    allocate(buf%icell(cap))
    allocate(buf%dunew(cap, nv))
    allocate(buf%ddivu(cap))
    allocate(buf%denew(cap))
  end subroutine scatter_buf_init

  subroutine scatter_buf_grow(buf)
    type(scatter_buf_t), intent(inout) :: buf
    integer :: new_cap, nv
    integer, allocatable :: tmp_icell(:)
    real(dp), allocatable :: tmp_dunew(:,:), tmp_ddivu(:), tmp_denew(:)

    new_cap = buf%capacity * 2
    nv = size(buf%dunew, 2)

    allocate(tmp_icell(new_cap))
    allocate(tmp_dunew(new_cap, nv))
    allocate(tmp_ddivu(new_cap))
    allocate(tmp_denew(new_cap))

    tmp_icell(1:buf%capacity) = buf%icell(1:buf%capacity)
    tmp_dunew(1:buf%capacity,:) = buf%dunew(1:buf%capacity,:)
    tmp_ddivu(1:buf%capacity) = buf%ddivu(1:buf%capacity)
    tmp_denew(1:buf%capacity) = buf%denew(1:buf%capacity)

    call move_alloc(tmp_icell, buf%icell)
    call move_alloc(tmp_dunew, buf%dunew)
    call move_alloc(tmp_ddivu, buf%ddivu)
    call move_alloc(tmp_denew, buf%denew)

    buf%capacity = new_cap
  end subroutine scatter_buf_grow

  ! Shrink buffer to target capacity if oversized (>4x target)
  subroutine scatter_buf_trim(buf, target_cap, nv)
    type(scatter_buf_t), intent(inout) :: buf
    integer, intent(in) :: target_cap, nv
    if(buf%capacity > 4 * target_cap .and. allocated(buf%icell)) then
       deallocate(buf%icell, buf%dunew, buf%ddivu, buf%denew)
       call scatter_buf_init(buf, target_cap, nv)
    end if
  end subroutine scatter_buf_trim

end module hydro_scatter_commons

! CPU gather and reflux scratch can exceed an OpenMP worker's stack when
! many passive fields are compiled in. Retain one heap workspace per worker
! for both CPU dispatch paths.
module hydro_godunov_workspace
  use amr_parameters, only: dp,nvector,ndim,twondim,twotondim
  use hydro_parameters, only: nvar,iu1,iu2,ju1,ju2,ku1,ku2,if1,if2,jf1,jf2,kf1,kf2
  implicit none
  private
  public :: u1,u2,uloc,uouter,flux,ensure_godunov_workspace
  real(dp), allocatable, save :: u1(:,:,:),u2(:,:,:),uloc(:,:,:,:,:)
  real(dp), allocatable, save :: uouter(:,:,:,:,:,:),flux(:,:,:,:,:,:)
!$omp threadprivate(u1,u2,uloc,uouter,flux)
contains
  subroutine ensure_godunov_workspace()
    if (allocated(uloc)) return
    allocate(u1(nvector,0:twondim,nvar),u2(nvector,twotondim,nvar))
    allocate(uloc(nvector,iu1:iu2,ju1:ju2,ku1:ku2,nvar))
    ! Axial slabs for five-point reconstruction, with transverse cells 0:3.
    allocate(uouter(nvector,2,0:3,0:3,nvar,ndim))
    allocate(flux(nvector,if1:if2,jf1:jf2,kf1:kf2,nvar,ndim))
  end subroutine ensure_godunov_workspace
end module hydro_godunov_workspace
#ifdef HYDRO_CUDA
!###########################################################
! Module for hybrid CPU/GPU hydro dispatch data structures
!###########################################################
module hydro_hybrid_commons
  use hydro_scatter_commons
  use amr_parameters, only: dp
  implicit none

  integer, parameter :: HYBRID_SUPER_SIZE = 16384
  integer, parameter :: INTERP_INIT_CAP = 131072   ! 128K interpolated cells

  type gpu_state_t
     ! GPU-gather stencil index buffers (H2D per flush, lightweight)
     integer,  allocatable :: super_stencil_idx(:,:,:,:)  ! (SUPER_SIZE, iu1:iu2, ju1:ju2, ku1:ku2)
     integer,  allocatable :: super_stencil_grav(:,:,:,:) ! (SUPER_SIZE, iu1:iu2, ju1:ju2, ku1:ku2)
     real(dp), allocatable :: super_interp_vals(:,:)      ! (nvar, interp_cap) AoS for GPU
     integer :: super_n_interp = 0
     integer :: interp_cap = 0
     ! D2H compact output buffers (scatter-reduce results)
     real(dp), allocatable :: super_add_unew(:,:,:)       ! (SUPER_SIZE, 8, nvar)
     real(dp), allocatable :: super_add_lm1(:,:,:)        ! (SUPER_SIZE, 6, nvar)
     real(dp), allocatable :: super_add_divu_l(:,:)       ! (SUPER_SIZE, 8) [pressure_fix]
     real(dp), allocatable :: super_add_enew_l(:,:)       ! (SUPER_SIZE, 8)
     real(dp), allocatable :: super_add_divu_lm1(:,:)     ! (SUPER_SIZE, 6)
     real(dp), allocatable :: super_add_enew_lm1(:,:)     ! (SUPER_SIZE, 6)
     ! Grid info
     integer,  allocatable :: super_ind_grid(:)           ! (SUPER_SIZE)
     integer :: off = 0
  end type gpu_state_t

  type(scatter_buf_t), allocatable, save :: scatter_bufs(:)
  type(gpu_state_t), allocatable, save :: gpu_states(:)
  integer, save :: hybrid_max_threads = 0

  ! Timing accumulators
  real(dp), save :: acc_gather = 0, acc_gpu = 0, acc_scatter_l = 0, acc_merge = 0
  real(dp), save :: acc_mesh_upload = 0, acc_omp_total = 0
  integer, save :: n_gpu_flushes = 0, n_cpu_batches = 0, n_hybrid_calls = 0

contains

  subroutine pin_4d_int(arr)
    use iso_c_binding, only: c_loc, c_long_long
    use hydro_cuda_interface, only: cuda_host_register_c
    integer, intent(in), target :: arr(:,:,:,:)
    integer :: irc
    irc = cuda_host_register_c(c_loc(arr), int(size(arr)*4, c_long_long))
  end subroutine

  subroutine pin_3d_dp(arr)
    use iso_c_binding, only: c_loc, c_long_long
    use hydro_cuda_interface, only: cuda_host_register_c
    real(dp), intent(in), target :: arr(:,:,:)
    integer :: irc
    irc = cuda_host_register_c(c_loc(arr), int(size(arr)*8, c_long_long))
  end subroutine

  subroutine grow_interp_vals(gstate, nvar_in)
    type(gpu_state_t), intent(inout) :: gstate
    integer, intent(in) :: nvar_in
    real(dp), allocatable :: tmp(:,:)
    integer :: new_cap
    new_cap = gstate%interp_cap * 2
    allocate(tmp(nvar_in, new_cap))
    tmp(:, 1:gstate%interp_cap) = gstate%super_interp_vals(:, 1:gstate%interp_cap)
    call move_alloc(tmp, gstate%super_interp_vals)
    gstate%interp_cap = new_cap
  end subroutine grow_interp_vals

end module hydro_hybrid_commons
#endif
!###########################################################
!###########################################################
!###########################################################
!###########################################################

! Periodic CPU Euler entropy trial. Exchange cell coefficients on
! same-level faces, and scatter accepted integrated fine fluxes
! to their coarse owners without resetting the parent accumulation.
module hydro_entropy_limiter
  use amr_parameters, only: dp
  use hydro_parameters, only: gamma
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  ! At a coarse/fine interface an incident flux can contain multiple fine
  ! faces and substeps accumulated in the coarse conservative state. Allow
  ! their floating-point summation residual as well as the thermal/K test.
  ! The bound remains relative to the local energy and requires positive heat.
  real(dp),parameter :: entropy_roundoff=128._dp*epsilon(1._dp)
  integer :: entropy_pass=0
  real(dp),allocatable :: entropy_blend(:),prior_blend(:),entropy_bound(:),incoming_bound(:)
  logical,allocatable :: needs_entropy_refinement(:)
contains
  pure real(dp) function thermal(u)
    real(dp),intent(in)::u(5)
    thermal=u(5)-.5_dp*sum(u(2:4)**2)/u(1)
  end function thermal

  pure real(dp) function old_entropy_bound(u)
    real(dp),intent(in)::u(5)
    old_entropy_bound=-1._dp
    if(.not.all(ieee_is_finite(u)).or.u(1)<=0._dp)return
    old_entropy_bound=thermal(u)/u(1)**gamma
  end function old_entropy_bound

  pure logical function entropy_admitted(u,bound)
    real(dp),intent(in)::u(5),bound
    real(dp)::required,slack
    entropy_admitted=.false.
    if(.not.all(ieee_is_finite(u)).or.u(1)<=0._dp.or.bound<0._dp)return
    required=bound*u(1)**gamma
    slack=entropy_roundoff*max(abs(u(5)),required)
    entropy_admitted=thermal(u)>0._dp.and.thermal(u)+slack>=required
  end function entropy_admitted

  pure logical function entropy_interior(u,bound)
    real(dp),intent(in)::u(5),bound
    real(dp)::required
    entropy_interior=.false.
    if(.not.all(ieee_is_finite(u)).or.u(1)<=0._dp.or.bound<0._dp)return
    required=bound*u(1)**gamma
    entropy_interior=thermal(u)>=required+entropy_roundoff*max(abs(u(5)),required)
  end function entropy_interior

  pure real(dp) function incident_blend(high,low,bound) result(fraction)
    real(dp),intent(in)::high(5),low(5),bound
    real(dp)::lower,upper,mid
    integer::i
    fraction=-1._dp
    if(.not.entropy_admitted(low,bound))return
    lower=0._dp;upper=1._dp
    fraction=upper
    if(.not.entropy_interior(low,bound))return
    do i=1,40
       mid=(lower+upper)*.5_dp
       if(entropy_interior(high+mid*(low-high),bound))then
          upper=mid
       else
          lower=mid
       endif
    enddo
    fraction=upper
  end function incident_blend
end module hydro_entropy_limiter

subroutine godunov_fine(ilevel)
  use amr_commons
  use hydro_commons
  use hydro_scatter_commons
  use hydro_entropy_limiter
#ifdef HYDRO_CUDA
  use cuda_commons
  use hydro_cuda_interface
#endif
!$ use omp_lib
  implicit none
  integer::ilevel
  !--------------------------------------------------------------------------
  ! This routine is a wrapper to the second order Godunov solver.
  ! Small grids (2x2x2) are gathered from level ilevel and sent to the
  ! hydro solver. On entry, hydro variables are gathered from array uold.
  ! On exit, unew has been updated.
  !--------------------------------------------------------------------------
  integer::igrid,ncache,ngrid
  integer::attempt,counts(2),global_counts(2),entropy_status
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  interface
     subroutine godfine1(ilevel, jgrid, mgrid, sbuf)
       use hydro_scatter_commons
       integer, intent(in) :: ilevel, jgrid, mgrid
       type(scatter_buf_t), intent(inout), optional :: sbuf
     end subroutine godfine1
  end interface
#ifdef HYDRO_CUDA
  logical, save :: cuda_init_done = .false.
#endif

  if(numbtot(1,ilevel)==0)return
  if(static)return
  if(dust_relative_motion.and.gpu_hydro)then
     write(*,*)'ERROR: forced hydro CUDA is unsupported for relative dust'
     call clean_stop;return
  endif
  if(verbose)write(*,111)ilevel

#ifdef HYDRO_CUDA
  ! One-time CUDA initialization (after hydro parameters are read)
  if (gpu_hydro .and. .not. cuda_init_done) then
     !$omp single
     call cuda_pool_init_f()
     if (cuda_available) then
        call hydro_cuda_init_f()
        if(myid==1) write(*,'(A,I2,A)') &
             ' CUDA hydro: initialized with ', cuda_n_streams, ' GPU streams'
     else
        if(myid==1) write(*,'(A)') &
             ' CUDA hydro: no GPU available, using CPU-only mode'
     end if
     cuda_init_done = .true.
     !$omp end single
  end if
#endif

  ! Loop over active grids by vector sweeps
  ncache=active(ilevel)%ngrid

#ifdef HYDRO_CUDA
  ! A GPU used by SNRT/dust must not implicitly enable the hydro dispatcher.
  if (gpu_hydro .and. cuda_available .and. hydro_cuda_initialized .and. &
       & scheme/='weno5' .and. scheme/='weno5ppm' .and. scheme/='ppm') then
     call godunov_fine_hybrid(ilevel, ncache)
  else
#endif

  if(hydro_entropy_limit)then
     allocate(entropy_blend(0:size(uold,1)),prior_blend(0:size(uold,1)),entropy_bound(size(uold,1)))
     entropy_blend=0._dp
     prior_blend=0._dp
     entropy_bound=-1._dp
     allocate(needs_entropy_refinement(size(uold,1)))
     needs_entropy_refinement=.false.
     entropy_pass=1
  endif

  ! Use critical section path (no scatter buffer) to match SRC FP order
  !$omp parallel do private(igrid,ngrid) schedule(dynamic)
  do igrid=1,ncache,nvector
     ngrid=MIN(nvector,ncache-igrid+1)
     call godfine1(ilevel, igrid, ngrid)
  end do
  !$omp end parallel do

  if(hydro_entropy_limit)then
     call entropy_update_counts(ilevel,counts)
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(counts,global_counts,2,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,entropy_status)
#else
     global_counts=counts
#endif
     if(global_counts(2)==0)then
        do attempt=1,8
           if(global_counts(1)==0)exit
           if(attempt>1)then
              ! Derive the next cell coefficients from the last accepted trial
              ! fluxes and immutable neighbor coefficients in prior_blend.
              entropy_pass=3
              !$omp parallel do private(igrid,ngrid) schedule(dynamic)
              do igrid=1,ncache,nvector
                 ngrid=min(nvector,ncache-igrid+1)
                 call godfine1(ilevel,igrid,ngrid)
              enddo
              !$omp end parallel do
           endif
           ! Resolve simultaneous restrictions from both owners before using any face.
           call make_virtual_fine_dp(entropy_blend(1),ilevel)
           entropy_pass=2
           !$omp parallel do private(igrid,ngrid) schedule(dynamic)
           do igrid=1,ncache,nvector
              ngrid=min(nvector,ncache-igrid+1)
              call godfine1(ilevel,igrid,ngrid)
           enddo
           prior_blend=entropy_blend
           call entropy_update_counts(ilevel,counts)
#ifndef WITHOUTMPI
           call MPI_ALLREDUCE(counts,global_counts,2,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,entropy_status)
#else
           global_counts=counts
#endif
           if(global_counts(2)>0)exit
        enddo
     endif
     entropy_pass=0
     deallocate(entropy_blend,prior_blend,entropy_bound,needs_entropy_refinement)
     if(any(global_counts/=0))then
        if(myid==1)write(*,*)'ERROR: hydro entropy limiter rejected step, level, pending, inadmissible:', &
             nstep_coarse,ilevel,global_counts
        call clean_stop
        return
     endif
  endif

#ifdef HYDRO_CUDA
  end if
#endif

111 format('  +Entering godunov_fine for level ',i2)
end subroutine godunov_fine

subroutine entropy_update_counts(ilevel,counts)
  use amr_commons
  use hydro_commons
  use hydro_entropy_limiter
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel
  integer,intent(out)::counts(2)
  integer::i,ind,cell
  counts=0
  !$omp parallel do private(i,ind,cell) reduction(+:counts) schedule(static)
  do i=1,active(ilevel)%ngrid
     do ind=1,twotondim
        cell=ICELL_OF(active(ilevel)%igrid(i),ind)
        if(son(cell)/=0)cycle
        needs_entropy_refinement(cell)=.false.
        if(entropy_bound(cell)<0._dp.or.entropy_blend(cell)<0._dp)then
           counts(2)=counts(2)+1
        else if(.not.entropy_admitted(unew(cell,1:5),entropy_bound(cell)))then
           if(entropy_pass==1)then
              if(entropy_blend(cell)>0._dp)then
                 counts(1)=counts(1)+1
              else
                 counts(2)=counts(2)+1
              endif
           else if(entropy_blend(cell)>=1._dp)then
              counts(2)=counts(2)+1
           else
              counts(1)=counts(1)+1
              needs_entropy_refinement(cell)=.true.
           endif
        else if(entropy_pass==1.and.entropy_blend(cell)>0._dp)then
           counts(1)=counts(1)+1
        endif
     enddo
  enddo
end subroutine entropy_update_counts

subroutine entropy_reset_child_bounds(ilevel)
  use amr_commons
  use hydro_commons, only: uold
  use hydro_entropy_limiter, only: incoming_bound
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel
  integer::rank,i,ind,ncopy
  real(dp),allocatable::previous_bound(:)
  if(allocated(incoming_bound))then
     if(size(incoming_bound)/=size(uold,1))call move_alloc(incoming_bound,previous_bound)
  endif
  if(.not.allocated(incoming_bound))then
     allocate(incoming_bound(size(uold,1)))
     incoming_bound=huge(1._dp)
     ! Block-indexed AMR capacity growth preserves the cell indices of existing grids.
     if(allocated(previous_bound))then
        ncopy=min(size(incoming_bound),size(previous_bound))
        incoming_bound(1:ncopy)=previous_bound(1:ncopy)
     endif
  endif
  do ind=1,twotondim
     do i=1,active(ilevel)%ngrid
        incoming_bound(ICELL_OF(active(ilevel)%igrid(i),ind))=huge(1._dp)
     enddo
     do rank=1,ncpu
        do i=1,reception(rank,ilevel)%ngrid
           incoming_bound(ICELL_OF(reception(rank,ilevel)%igrid(i),ind))=huge(1._dp)
        enddo
     enddo
  enddo
end subroutine entropy_reset_child_bounds

subroutine entropy_receive_child_bounds(ilevel)
  use amr_commons, only: nlevelmax,numbtot
  use hydro_entropy_limiter, only: incoming_bound
  implicit none
  integer,intent(in)::ilevel
  if(ilevel<nlevelmax)then
     if(numbtot(1,ilevel+1)>0)call make_virtual_reverse_min_dp(incoming_bound,ilevel)
  endif
end subroutine entropy_receive_child_bounds
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine set_unew(ilevel)
  use amr_commons
  use hydro_commons
#include "amr_index.h"
  implicit none
  integer::ilevel
  !--------------------------------------------------------------------------
  ! This routine sets array unew to its initial value uold before calling
  ! the hydro scheme. unew is set to zero in virtual boundaries.
  !--------------------------------------------------------------------------
  integer::i,ivar,irad,ind,icpu
  real(dp)::d,u,v,w,e

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  if(hydro_entropy_limit)call entropy_reset_child_bounds(ilevel)

  ! Set unew to uold for myid cells
!$omp parallel do private(ind,ivar,i,d,u,v,w,e,irad) schedule(dynamic)
  do ind=1,twotondim
     do ivar=1,nvar
        do i=1,active(ilevel)%ngrid
           unew(ICELL_OF(active(ilevel)%igrid(i),ind),ivar) = uold(ICELL_OF(active(ilevel)%igrid(i),ind),ivar)
        end do
     end do
     if(pressure_fix)then
        do i=1,active(ilevel)%ngrid
           divu(ICELL_OF(active(ilevel)%igrid(i),ind)) = 0.0
        end do
        do i=1,active(ilevel)%ngrid
           d=max(uold(ICELL_OF(active(ilevel)%igrid(i),ind),1),smallr)
           u=0.0; v=0.0; w=0.0
           if(ndim>0)u=uold(ICELL_OF(active(ilevel)%igrid(i),ind),2)/d
           if(ndim>1)v=uold(ICELL_OF(active(ilevel)%igrid(i),ind),3)/d
           if(ndim>2)w=uold(ICELL_OF(active(ilevel)%igrid(i),ind),4)/d
           e=uold(ICELL_OF(active(ilevel)%igrid(i),ind),ndim+2)-0.5*d*(u**2+v**2+w**2)
#if NENER>0
           do irad=1,nener
              e=e-uold(ICELL_OF(active(ilevel)%igrid(i),ind),ndim+2+irad)
           end do
#endif
           enew(ICELL_OF(active(ilevel)%igrid(i),ind))=e
        end do
     end if
  end do

  ! Set unew to 0 for virtual boundary cells
  do icpu=1,ncpu
!$omp parallel do private(ind,ivar,i) schedule(dynamic)
  do ind=1,twotondim
     do ivar=1,nvar
        do i=1,reception(icpu,ilevel)%ngrid
           unew(ICELL_OF(reception(icpu,ilevel)%igrid(i),ind),ivar)=0.0
        end do
     end do
     if(pressure_fix)then
        do i=1,reception(icpu,ilevel)%ngrid
           divu(ICELL_OF(reception(icpu,ilevel)%igrid(i),ind)) = 0.0
           enew(ICELL_OF(reception(icpu,ilevel)%igrid(i),ind)) = 0.0
        end do
     end if
  end do
  end do

111 format('  +Entering set_unew for level ',i2)

end subroutine set_unew
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine set_uold(ilevel)
#ifdef DUST_DYNAMICS
  use dust_dynamics_runtime, only: dust_dynamics_eos
#endif
  use amr_commons
  use hydro_commons
  use poisson_commons
#include "amr_index.h"
  implicit none
  integer::ilevel
  !---------------------------------------------------------
  ! This routine sets array uold to its new value unew
  ! after the hydro step.
  !---------------------------------------------------------
  integer::i,ivar,irad,ind,nx_loc,ind_cell
  real(dp)::scale,d,u,v,w
  real(dp)::e_kin,e_cons,e_prim,e_trunc,div,dx,fact,d_old
#ifdef GRACKLE_CLOSURE_TRACE
  logical,save::closure_reported=.false.
  real(dp)::closure_old,closure_new
#endif
#ifdef DUST_DYNAMICS
  integer::phase_status,phase_bad,phase_all_bad,phase_info
  real(dp)::phase_thermal,phase_ke,phase_v(3),phase_speed(3)
  include 'mpif.h'
#endif

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  nx_loc=icoarse_max-icoarse_min+1
  scale=boxlen/dble(nx_loc)
  dx=0.5d0**ilevel*scale


  ! Add gravity source terms to unew
  if(poisson)then
     call add_gravity_source_terms(ilevel)
  end if


  ! Add non conservative pdV terms to unew
  ! for thermal and/or non-thermal energies
  if(pressure_fix.OR.nener>0)then
     call add_pdv_source_terms(ilevel)
  endif


#ifdef DUST_DYNAMICS
  if(dust_relative_motion)then
     phase_bad=0
     do ind=1,twotondim
        do i=1,active(ilevel)%ngrid
           ind_cell=ICELL_OF(active(ilevel)%igrid(i),ind)
           call dust_dynamics_eos(unew(ind_cell,:),phase_thermal,phase_ke,phase_v,phase_speed,phase_status)
           if(phase_status/=0)phase_bad=1
           if(any(unew(ind_cell,ndim+3+nener:idust_momentum-1)<0))phase_bad=1
        enddo
     enddo
     call MPI_ALLREDUCE(phase_bad,phase_all_bad,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,phase_info)
     if(phase_all_bad/=0.or.phase_info/=0)then
        if(myid==1)write(*,*)'ERROR: relative dust hydro update rejected before uold commit'
        call MPI_ABORT(MPI_COMM_WORLD,11,phase_info)
     endif
  endif
#endif
#ifdef GRACKLE_CLOSURE_TRACE
  ! Inspect the complete conservative update after reverse exchange, before
  ! committing it. Limit output to the first affected leaf on this rank.
  if(cooling_method=='grackle_neq'.and..not.closure_reported)then
     do ind=1,twotondim
        do i=1,active(ilevel)%ngrid
           ind_cell=ICELL_OF(active(ilevel)%igrid(i),ind)
           if(son(ind_cell)/=0)cycle
           closure_old=uold(ind_cell,ichem)+uold(ind_cell,ichem+1)+ &
                uold(ind_cell,imetal)-uold(ind_cell,1)
           closure_new=unew(ind_cell,ichem)+unew(ind_cell,ichem+1)+ &
                unew(ind_cell,imetal)-unew(ind_cell,1)
           if(abs(closure_new)<=1d-8*unew(ind_cell,1))cycle
           write(*,*)'GRACKLE_CLOSURE_HYDRO rank/step/level/cell:',myid,nstep_coarse,ilevel,ind_cell
           write(*,'(A,5ES25.16)')'GRACKLE_CLOSURE_OLD rho/H/He/Z/residual ', &
                uold(ind_cell,1),uold(ind_cell,ichem),uold(ind_cell,ichem+1),uold(ind_cell,imetal),closure_old
           write(*,'(A,5ES25.16)')'GRACKLE_CLOSURE_NEW rho/H/He/Z/residual ', &
                unew(ind_cell,1),unew(ind_cell,ichem),unew(ind_cell,ichem+1),unew(ind_cell,imetal),closure_new
           closure_reported=.true.
           exit
        enddo
        if(closure_reported)exit
     enddo
  endif
#endif
  ! Set uold to unew for myid cells
!$omp parallel do private(ind,ivar,i,ind_cell,d,u,v,w,e_kin,e_cons,e_prim,div,e_trunc)
  do ind=1,twotondim
     do ivar=1,nvar
        do i=1,active(ilevel)%ngrid
           uold(ICELL_OF(active(ilevel)%igrid(i),ind),ivar) = unew(ICELL_OF(active(ilevel)%igrid(i),ind),ivar)
        end do
     end do
     if(pressure_fix)then
        ! Correct total energy if internal energy is too small
        do i=1,active(ilevel)%ngrid
           ind_cell=ICELL_OF(active(ilevel)%igrid(i),ind)
           d=max(uold(ind_cell,1),smallr)
           u=0.0; v=0.0; w=0.0
           if(ndim>0)u=uold(ind_cell,2)/d
           if(ndim>1)v=uold(ind_cell,3)/d
           if(ndim>2)w=uold(ind_cell,4)/d
           e_kin=0.5*d*(u**2+v**2+w**2)
#if NENER>0
           do irad=1,nener
              e_kin=e_kin+uold(ind_cell,ndim+2+irad)
           end do
#endif
           e_cons=uold(ind_cell,ndim+2)-e_kin
           e_prim=enew(ind_cell)
           ! Note: here divu=-div.u*dt
           div=abs(divu(ind_cell))*dx/dtnew(ilevel)
           e_trunc=beta_fix*d*max(div,3.0*hexp*dx)**2
           if(e_cons<e_trunc)then
              uold(ind_cell,ndim+2)=e_prim+e_kin
           end if
        end do
     end if
     ! Apply eEOS polytropic floor to conserved energy after hydro update
     if(eeos_poly_coeff > 0d0)then
        do i=1,active(ilevel)%ngrid
           ind_cell=ICELL_OF(active(ilevel)%igrid(i),ind)
           d=max(uold(ind_cell,1),smallr)
           u=0.0; v=0.0; w=0.0
           if(ndim>0)u=uold(ind_cell,2)/d
           if(ndim>1)v=uold(ind_cell,3)/d
           if(ndim>2)w=uold(ind_cell,4)/d
           e_kin=0.5*d*(u**2+v**2+w**2)
#if NENER>0
           do irad=1,nener
              e_kin=e_kin+uold(ind_cell,ndim+2+irad)
           end do
#endif
           e_cons=uold(ind_cell,ndim+2)-e_kin
           if(e_cons < eeos_poly_coeff * d**eeos_poly_alpha)then
              uold(ind_cell,ndim+2) = eeos_poly_coeff * d**eeos_poly_alpha + e_kin
           end if
        end do
     end if
  end do

111 format('  +Entering set_uold for level ',i2)

end subroutine set_uold


!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine add_gravity_source_terms(ilevel)
#ifdef DUST_DYNAMICS
  use dust_phase_state, only: dust_phase_gravity
#endif
  use amr_commons
  use hydro_commons
  use poisson_commons
#include "amr_index.h"
  implicit none
  integer::ilevel
  !--------------------------------------------------------------------------
  ! This routine adds to unew the gravity source terms
  ! with only half a time step. Only the momentum and the
  ! total energy are modified in array unew.
  !--------------------------------------------------------------------------
  integer::i,ivar,ind,nx_loc,ind_cell
#ifdef DUST_DYNAMICS
  integer::phase_status
#endif
  real(dp)::d,u,v,w,e_kin,e_prim,d_old,fact

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  ! Add gravity source term at time t with half time step
! do ind=1,twotondim
!    iskip=ncoarse+(ind-1)*ngridmax
!    do i=1,active(ilevel)%ngrid
!$omp parallel do private(ind,i,ind_cell,d,u,v,w,e_kin,d_old,e_prim,fact) &
#ifdef DUST_DYNAMICS
!$omp& private(phase_status) &
#endif
!$omp& schedule(static)
  do i=1,active(ilevel)%ngrid
     do ind=1,twotondim
        ind_cell=ICELL_OF(active(ilevel)%igrid(i),ind)
#ifdef DUST_DYNAMICS
        if(dust_relative_motion)then
           call dust_phase_gravity(unew(ind_cell,:),uold(ind_cell,:),f(ind_cell,:),.5d0*dtnew(ilevel),phase_status)
           if(phase_status/=0)call clean_stop
           cycle
        endif
#endif
        d=max(unew(ind_cell,1),smallr)
        u=0.0; v=0.0; w=0.0
        if(ndim>0)u=unew(ind_cell,2)/d
        if(ndim>1)v=unew(ind_cell,3)/d
        if(ndim>2)w=unew(ind_cell,4)/d
        e_kin=0.5*d*(u**2+v**2+w**2)
        e_prim=unew(ind_cell,ndim+2)-e_kin
        d_old=max(uold(ind_cell,1),smallr)
        fact=d_old/d*0.5*dtnew(ilevel)
        if(ndim>0)then
           u=u+f(ind_cell,1)*fact
           unew(ind_cell,2)=d*u
        endif
        if(ndim>1)then
           v=v+f(ind_cell,2)*fact
           unew(ind_cell,3)=d*v
        end if
        if(ndim>2)then
           w=w+f(ind_cell,3)*fact
           unew(ind_cell,4)=d*w
        endif
        e_kin=0.5*d*(u**2+v**2+w**2)
        unew(ind_cell,ndim+2)=e_prim+e_kin
     end do
  end do

111 format('  +Entering add_gravity_source_terms for level ',i2)

end subroutine add_gravity_source_terms
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine add_pdv_source_terms(ilevel)
  use amr_commons
  use hydro_commons
  implicit none
  integer:: ncache, igrid,ngrid,ilevel

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  ncache = active(ilevel)%ngrid
!$omp parallel do private(igrid,ngrid) schedule(dynamic)
  do igrid=1, ncache, nvector
     ngrid = MIN(nvector,ncache-igrid+1)
     call sub_add_pdv_source_terms(ilevel,igrid,ngrid)
  enddo
111 format('  +Entering add_pdv_source_terms for level ',i2)
end subroutine add_pdv_source_terms

subroutine sub_add_pdv_source_terms(ilevel,igrid,ngrid)
#ifdef DUST_DYNAMICS
  use dust_phase_state, only: dust_phase_gas_velocity
#endif
  use amr_commons
  use hydro_commons
  use morton_hash
#include "amr_index.h"
  implicit none
  integer::ilevel
  !---------------------------------------------------------
  ! This routine adds the pdV source term to the internal
  ! energy equation and to the non-thermal energy equations.
  !---------------------------------------------------------
  integer::i,ivar,irad,ind,nx_loc,ind_cell1
  integer::ncache,igrid,ngrid,idim,id1,ig1,id2,ig2
  integer,dimension(1:3,1:2,1:8)::iii,jjj
  real(dp)::scale,dx,dx_loc,d,u,v,w,eold

  integer ,dimension(1:nvector)::ind_grid,ind_cell
  integer ,dimension(1:nvector,0:twondim)::igridn
  integer ,dimension(1:nvector,1:ndim)::ind_left,ind_right
  real(dp),dimension(1:nvector,1:ndim,1:ndim)::velg,veld
  real(dp),dimension(1:nvector,1:ndim)::dx_g,dx_d
  real(dp),dimension(1:nvector)::divu_loc


  nx_loc=icoarse_max-icoarse_min+1
  scale=boxlen/dble(nx_loc)
  dx=0.5d0**ilevel
  dx_loc=dx*scale

  iii(1,1,1:8)=(/1,0,1,0,1,0,1,0/); jjj(1,1,1:8)=(/2,1,4,3,6,5,8,7/)
  iii(1,2,1:8)=(/0,2,0,2,0,2,0,2/); jjj(1,2,1:8)=(/2,1,4,3,6,5,8,7/)
  iii(2,1,1:8)=(/3,3,0,0,3,3,0,0/); jjj(2,1,1:8)=(/3,4,1,2,7,8,5,6/)
  iii(2,2,1:8)=(/0,0,4,4,0,0,4,4/); jjj(2,2,1:8)=(/3,4,1,2,7,8,5,6/)
  iii(3,1,1:8)=(/5,5,5,5,0,0,0,0/); jjj(3,1,1:8)=(/5,6,7,8,1,2,3,4/)
  iii(3,2,1:8)=(/0,0,0,0,6,6,6,6/); jjj(3,2,1:8)=(/5,6,7,8,1,2,3,4/)

  ! Loop over myid grids by vector sweeps
! do igrid=1,ncache,nvector

     ! Gather nvector grids
!    ngrid=MIN(nvector,ncache-igrid+1)
     do i=1,ngrid
        ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
        ! Gather neighboring grids
        igridn(i,0)=ind_grid(i)
     end do
     do idim=1,ndim
        do i=1,ngrid
           igridn(i,2*idim-1)=morton_nbor_grid(ind_grid(i),ilevel,2*idim-1)
           igridn(i,2*idim  )=morton_nbor_grid(ind_grid(i),ilevel,2*idim  )
           ind_left (i,idim)=morton_nbor_cell(ind_grid(i),ilevel,2*idim-1)
           ind_right(i,idim)=morton_nbor_cell(ind_grid(i),ilevel,2*idim  )
        end do
     end do

     ! Loop over cells
     do ind=1,twotondim

        ! Compute central cell index
        do i=1,ngrid
           ind_cell(i)=ICELL_OF(ind_grid(i),ind)
        end do

        ! Gather all neighboring velocities
        do idim=1,ndim
           id1=jjj(idim,1,ind); ig1=iii(idim,1,ind)
           do i=1,ngrid
              if(igridn(i,ig1)>0)then
                 velg(i,idim,1:ndim) = uold(ICELL_OF(igridn(i,ig1),id1),2:ndim+1)/max(uold(ICELL_OF(igridn(i,ig1),id1),1),smallr)
#ifdef DUST_DYNAMICS
                 if(dust_relative_motion)velg(i,idim,:)=dust_phase_gas_velocity(uold(ICELL_OF(igridn(i,ig1),id1),:))
#endif
                 dx_g(i,idim) = dx_loc
              else
                 velg(i,idim,1:ndim) = uold(ind_left(i,idim),2:ndim+1)/max(uold(ind_left(i,idim),1),smallr)
#ifdef DUST_DYNAMICS
                 if(dust_relative_motion)velg(i,idim,:)=dust_phase_gas_velocity(uold(ind_left(i,idim),:))
#endif
                 dx_g(i,idim) = dx_loc*1.5_dp
              end if
           enddo
           id2=jjj(idim,2,ind); ig2=iii(idim,2,ind)
           do i=1,ngrid
              if(igridn(i,ig2)>0)then
                 veld(i,idim,1:ndim)= uold(ICELL_OF(igridn(i,ig2),id2),2:ndim+1)/max(uold(ICELL_OF(igridn(i,ig2),id2),1),smallr)
#ifdef DUST_DYNAMICS
                 if(dust_relative_motion)veld(i,idim,:)=dust_phase_gas_velocity(uold(ICELL_OF(igridn(i,ig2),id2),:))
#endif
                 dx_d(i,idim)=dx_loc
              else
                 veld(i,idim,1:ndim)= uold(ind_right(i,idim),2:ndim+1)/max(uold(ind_right(i,idim),1),smallr)
#ifdef DUST_DYNAMICS
                 if(dust_relative_motion)veld(i,idim,:)=dust_phase_gas_velocity(uold(ind_right(i,idim),:))
#endif
                 dx_d(i,idim)=dx_loc*1.5_dp
              end if
           enddo
        end do
        ! End loop over dimensions

        ! Compute divu = Trace G
        divu_loc(1:ngrid)=0.0d0
        do i=1,ngrid
           do idim=1,ndim
              divu_loc(i) = divu_loc(i) + (veld(i,idim,idim)-velg(i,idim,idim)) &
                   &                    / (dx_g(i,idim)     +dx_d(i,idim))
           enddo
        end do

        ! Update thermal internal energy
        if(pressure_fix)then
           do i=1,ngrid
              ! Compute old thermal energy
              d=max(uold(ind_cell(i),1),smallr)
              u=0.0; v=0.0; w=0.0
              if(ndim>0)u=uold(ind_cell(i),2)/d
              if(ndim>1)v=uold(ind_cell(i),3)/d
              if(ndim>2)w=uold(ind_cell(i),4)/d
              eold=uold(ind_cell(i),ndim+2)-0.5*d*(u**2+v**2+w**2)
#if NENER>0
              do irad=1,nener
                 eold=eold-uold(ind_cell(i),ndim+2+irad)
              end do
#endif
              ! Add -pdV term
              enew(ind_cell(i))=enew(ind_cell(i)) &
                   & -(gamma-1.0d0)*eold*divu_loc(i)*dtnew(ilevel)
           end do
        end if

#if NENER>0
        do irad=1,nener
           do i=1,ngrid
              ! Add -pdV term
              unew(ind_cell(i),ndim+2+irad)=unew(ind_cell(i),ndim+2+irad) &
                & -(gamma_rad(irad)-1.0d0)*uold(ind_cell(i),ndim+2+irad)*divu_loc(i)*dtnew(ilevel)
           end do
        end do
#endif

     enddo
     ! End loop over cells
! end do
  ! End loop over grids
end subroutine sub_add_pdv_source_terms





!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine godfine1(ilevel, jgrid, mgrid, sbuf)
  use amr_commons
  use hydro_commons
  use hydro_entropy_limiter
  use hydro_godunov_workspace, only: u1,u2,uloc,uouter,flux,ensure_godunov_workspace
  use hydro_scatter_commons
  use poisson_commons
  use morton_hash
#ifdef HYDRO_CUDA
  use iso_c_binding, only: c_int, c_double
  use cuda_commons
  use hydro_cuda_interface
#endif
#include "amr_index.h"
  implicit none
  integer, intent(in) :: ilevel, jgrid, mgrid
  type(scatter_buf_t), intent(inout), optional :: sbuf
  integer,dimension(1:nvector)::ind_grid
  integer:: ngrid
  !-------------------------------------------------------------------
  ! This routine gathers first hydro variables from neighboring grids
  ! to set initial conditions in a 6x6x6 grid. It interpolate from
  ! coarser level missing grid variables. It then calls the
  ! Godunov solver that computes fluxes. These fluxes are zeroed at
  ! coarse-fine boundaries, since contribution from finer levels has
  ! already been taken into account. Conservative variables are updated
  ! and stored in array unew(:), both at the current level and at the
  ! coarser level if necessary.
  !-------------------------------------------------------------------
  integer ,dimension(1:nvector,1:threetondim     )::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim       )::nbors_father_grids
  integer ,dimension(1:nvector,0:twondim         )::ibuffer_father
! real(dp),dimension(1:nvector,0:twondim  ,1:ndim)::g1=0.0d0
! real(dp),dimension(1:nvector,1:twotondim,1:ndim)::g2=0.0d0

  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ndim)::gloc
  real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:2,1:ndim)::tmp
  logical ,dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2)::ok

  integer,dimension(1:nvector)::igrid_nbor,ind_cell,ind_cell2,ind_buffer, ind_buffer2,ind_exist,ind_nexist

  integer::i,j,ivar,idim,ind_son,ind_father,nbuffer,ibuffer
  integer::i0,j0,k0,i1,j1,k1,i2,j2,k2,i3,j3,k3,nx_loc,nb_noneigh,nb_noneigh2,nexist
  integer::igridn_tmp
  integer::icell_nbor,idx
  logical::outer_complete,need_llf
  integer::stencil_cell(nvector,iu1:iu2,ju1:ju2,ku1:ku2)
  integer::position(3),left(3),right(3),offset(3),cell,axis,side,left_cell,right_cell
  real(dp)::high(5),low(5),blend,neighbor_entropy,delta_blend
  real(dp),allocatable,save::low_flux(:,:,:,:,:,:),low_tmp(:,:,:,:,:,:)
  !$omp threadprivate(low_flux,low_tmp)
  real(dp)::acc_unew(1:nvar),acc_ddivu,acc_denew
  integer::i1min,i1max,j1min,j1max,k1min,k1max
  integer::i2min,i2max,j2min,j2max,k2min,k2max
  integer::i3min,i3max,j3min,j3max,k3min,k3max
  real(dp)::dx,scale,oneontwotondim

#ifdef HYDRO_CUDA
  integer :: stream_slot
  logical :: use_gpu
#endif


  call ensure_godunov_workspace()
  gloc = 0.0d0
  if(entropy_pass/=0)stencil_cell=0
  ngrid = mgrid

  do i=1,ngrid
     ind_grid(i)=active(ilevel)%igrid(jgrid+i-1)
  end do

  if(entropy_pass==3)then
     need_llf=.false.
     do i=1,ngrid
        do ind_son=1,twotondim
           cell=ICELL_OF(ind_grid(i),ind_son)
           need_llf=need_llf.or.needs_entropy_refinement(cell)
        enddo
     enddo
     if(.not.need_llf)return
  endif

  oneontwotondim = 1.d0/dble(twotondim)

  ! Mesh spacing in that level
  nx_loc=icoarse_max-icoarse_min+1
  scale=boxlen/dble(nx_loc)
  dx=0.5D0**ilevel*scale

  ! Integer constants
  i1min=0; i1max=0; i2min=0; i2max=0; i3min=1; i3max=1
  j1min=0; j1max=0; j2min=0; j2max=0; j3min=1; j3max=1
  k1min=0; k1max=0; k2min=0; k2max=0; k3min=1; k3max=1
  if(ndim>0)then
     i1max=2; i2max=1; i3max=2
  end if
  if(ndim>1)then
     j1max=2; j2max=1; j3max=2
  end if
  if(ndim>2)then
     k1max=2; k2max=1; k3max=2
  end if

  !------------------------------------------
  ! Gather 3^ndim neighboring father cells
  !------------------------------------------
  do i=1,ngrid
     ind_cell(i)=father(ind_grid(i))
  end do
  call get3cubefather(ind_cell,nbors_father_cells,nbors_father_grids,ngrid,ilevel)

  !---------------------------
  ! Gather 6x6x6 cells stencil
  !---------------------------
  ! Loop over 3x3x3 neighboring father cells
  do k1=k1min,k1max
  do j1=j1min,j1max
  do i1=i1min,i1max

     ! Check if neighboring grid exists
     nbuffer=0
     nexist=0
     ind_father=1+i1+3*j1+9*k1
     do i=1,ngrid
        igrid_nbor(i)=son(nbors_father_cells(i,ind_father))
        if(igrid_nbor(i)>0) then
           nexist=nexist+1
           ind_exist(nexist)=i
        else
          nbuffer=nbuffer+1
          ind_nexist(nbuffer)=i
          ind_buffer(nbuffer)=nbors_father_cells(i,ind_father)
        end if
     end do

     ! If not, interpolate hydro variables from parent cells
     if(nbuffer>0)then
        call getnborfather(ind_buffer,ibuffer_father,nbuffer,ilevel)
        do j=0,twondim
           do ivar=1,nvar
              do i=1,nbuffer
                 u1(i,j,ivar)=uold(ibuffer_father(i,j),ivar)
              end do
           end do
        end do
        call interpol_hydro(u1,u2,nbuffer)
     endif

     ! Loop over 2x2x2 cells
     do k2=k2min,k2max
     do j2=j2min,j2max
     do i2=i2min,i2max

        ind_son=1+i2+2*j2+4*k2
        do i=1,nexist
           ind_cell(i)=ICELL_OF(igrid_nbor(ind_exist(i)),ind_son)
        end do

        i3=1; j3=1; k3=1
        if(ndim>0)i3=1+2*(i1-1)+i2
        if(ndim>1)j3=1+2*(j1-1)+j2
        if(ndim>2)k3=1+2*(k1-1)+k2

        if(entropy_pass/=0)then
           do i=1,nexist
              stencil_cell(ind_exist(i),i3,j3,k3)=ind_cell(i)
           enddo
        endif

        ! Gather hydro variables
        do ivar=1,nvar
           do i=1,nexist
              uloc(ind_exist(i),i3,j3,k3,ivar)=uold(ind_cell(i),ivar)
           end do
           do i=1,nbuffer
              uloc(ind_nexist(i),i3,j3,k3,ivar)=u2(i,ind_son,ivar)
           end do
        end do

        ! Gather gravitational acceleration
        if(poisson)then
           do idim=1,ndim
              do i=1,nexist
                 gloc(ind_exist(i),i3,j3,k3,idim)=f(ind_cell(i),idim)
              end do
              ! Use straight injection for buffer cells
              do i=1,nbuffer
                 gloc(ind_nexist(i),i3,j3,k3,idim)=f(ibuffer_father(i,0),idim)
              end do
           end do
        end if

        ! Gather refinement flag
        do i=1,nexist
           ok(ind_exist(i),i3,j3,k3)=son(ind_cell(i))>0
        end do
        do i=1,nbuffer
           ok(ind_nexist(i),i3,j3,k3)=.false.
        end do

     end do
     end do
     end do
     ! End loop over cells

  end do
  end do
  end do
  ! End loop over neighboring grids

  ! WENO5 and PPM require one cell beyond the ordinary 6-cell stencil at
  ! each end of every coordinate line.  Gather only those six 4x4 slabs,
  ! rather than expanding every local work array to a full 8x8x8 cube.
  if(scheme=='weno5'.or.scheme=='weno5ppm'.or.scheme=='ppm')then
     call gather_five_point_outer(ilevel,ind_grid,uouter,ngrid,outer_complete)
     if(.not.outer_complete)then
        write(*,*)'FATAL: incomplete five-point hydro halo',myid,ilevel
        stop 2
     end if
  end if

  !-----------------------------------------------
  ! Compute flux using second-order Godunov method
  !-----------------------------------------------

  if(entropy_pass==1)then
     do k3=1,2
        do j3=1,2
           do i3=1,2
              position=[i3,j3,k3]
              do i=1,ngrid
                 cell=stencil_cell(i,i3,j3,k3)
                 if(son(cell)/=0)cycle
                 entropy_bound(cell)=min(incoming_bound(cell),old_entropy_bound(uloc(i,i3,j3,k3,1:5)))
                 do axis=1,3
                    do side=-1,1,2
                       offset=position
                       offset(axis)=offset(axis)+side
                       neighbor_entropy=old_entropy_bound(uloc(i,offset(1),offset(2),offset(3),1:5))
                       entropy_bound(cell)=min(entropy_bound(cell),neighbor_entropy)
                    enddo
                 enddo
              enddo
           enddo
        enddo
     enddo
  endif

#ifdef HYDRO_CUDA
  use_gpu = .false.
  if (gpu_hydro .and. cuda_available .and. hydro_cuda_initialized .and. &
       & scheme/='weno5' .and. scheme/='weno5ppm' .and. scheme/='ppm') then
     stream_slot = int(cuda_acquire_stream_c())
     if (stream_slot >= 0) then
        use_gpu = .true.
        call hydro_cuda_unsplit_async_f( &
             uloc, gloc, flux, tmp, &
             real(dx, c_double), real(dx, c_double), real(dx, c_double), &
             real(dtnew(ilevel), c_double), &
             int(ngrid, c_int), int(nvector, c_int), int(stream_slot, c_int))
        call hydro_cuda_unsplit_sync_f( &
             flux, tmp, int(ngrid, c_int), int(stream_slot, c_int))
        call cuda_release_stream_c(int(stream_slot, c_int))
     end if
  end if
  if (.not. use_gpu) then
     call unsplit(uloc,gloc,flux,tmp,dx,dx,dx,dtnew(ilevel),ngrid,uouter)
  end if
#else
  call unsplit(uloc,gloc,flux,tmp,dx,dx,dx,dtnew(ilevel),ngrid,uouter)
#endif


  !------------------------------------------------
  ! Reset flux along direction at refined interface
  !------------------------------------------------
  do idim=1,ndim
     i0=0; j0=0; k0=0
     if(idim==1)i0=1
     if(idim==2)j0=1
     if(idim==3)k0=1
     do k3=k3min,k3max+k0
     do j3=j3min,j3max+j0
     do i3=i3min,i3max+i0
        do ivar=1,nvar
           do i=1,ngrid
              if(ok(i,i3-i0,j3-j0,k3-k0) .or. ok(i,i3,j3,k3))then
                 flux(i,i3,j3,k3,ivar,idim)=0.0d0
              end if
           end do
        end do
        if(pressure_fix)then
        do ivar=1,2
           do i=1,ngrid
              if(ok(i,i3-i0,j3-j0,k3-k0) .or. ok(i,i3,j3,k3))then
                 tmp (i,i3,j3,k3,ivar,idim)=0.0d0
              end if
           end do
        end do
        end if
     end do
     end do
     end do
  end do
  if(entropy_pass/=0)then
     need_llf=.false.
     do k3=1,2
        do j3=1,2
           do i3=1,2
              do i=1,ngrid
                 cell=stencil_cell(i,i3,j3,k3)
                 if(son(cell)/=0)cycle
                 if(entropy_pass==1)then
                    high=unew(cell,1:5)+face_increment(flux,i,i3,j3,k3)
                    if(entropy_admitted(high,entropy_bound(cell)))cycle
                    entropy_blend(cell)=-1._dp
                    need_llf=.true.
                 else if(entropy_pass==2)then
                    need_llf=need_llf.or.any_incident_blend(i,i3,j3,k3)
                 else
                    need_llf=need_llf.or.needs_entropy_refinement(cell)
                 endif
              enddo
           enddo
        enddo
     enddo
     if(need_llf)then
        if(.not.allocated(low_flux))then
           allocate(low_flux(nvector,if1:if2,jf1:jf2,kf1:kf2,nvar,ndim))
           allocate(low_tmp(nvector,if1:if2,jf1:jf2,kf1:kf2,2,ndim))
        endif
        call unsplit_hydro_kernel(uloc,gloc,low_flux,low_tmp,dx,dx,dx,dtnew(ilevel),ngrid,uouter,.true.)
  do idim=1,ndim
     i0=0; j0=0; k0=0
     if(idim==1)i0=1
     if(idim==2)j0=1
     if(idim==3)k0=1
     do k3=k3min,k3max+k0
     do j3=j3min,j3max+j0
     do i3=i3min,i3max+i0
        do ivar=1,nvar
           do i=1,ngrid
              if(ok(i,i3-i0,j3-j0,k3-k0) .or. ok(i,i3,j3,k3))then
                 low_flux(i,i3,j3,k3,ivar,idim)=0.0d0
              end if
           end do
        end do
        if(pressure_fix)then
        do ivar=1,2
           do i=1,ngrid
              if(ok(i,i3-i0,j3-j0,k3-k0) .or. ok(i,i3,j3,k3))then
                 low_tmp (i,i3,j3,k3,ivar,idim)=0.0d0
              end if
           end do
        end do
        end if
     end do
     end do
     end do
  end do
        if(entropy_pass==1)then
           do k3=1,2
              do j3=1,2
                 do i3=1,2
                    do i=1,ngrid
                       cell=stencil_cell(i,i3,j3,k3)
                       if(entropy_blend(cell)>=0._dp)cycle
                       high=unew(cell,1:5)+face_increment(flux,i,i3,j3,k3)
                       low=unew(cell,1:5)+face_increment(low_flux,i,i3,j3,k3)
                       entropy_blend(cell)=incident_blend(high,low,entropy_bound(cell))
                    enddo
                 enddo
              enddo
           enddo
        else if(entropy_pass==3)then
           do k3=1,2
              do j3=1,2
                 do i3=1,2
                    do i=1,ngrid
                       cell=stencil_cell(i,i3,j3,k3)
                       if(.not.needs_entropy_refinement(cell))cycle
                       entropy_blend(cell)=refine_blend(i,[i3,j3,k3],cell)
                    enddo
                 enddo
              enddo
           enddo
           return
        else
           do axis=1,3
              offset=2
              offset(axis)=3
              do k3=1,offset(3)
                 do j3=1,offset(2)
                    do i3=1,offset(1)
                       right=[i3,j3,k3]
                       left=right
                       left(axis)=left(axis)-1
                       do i=1,ngrid
                          left_cell=stencil_cell(i,left(1),left(2),left(3))
                          right_cell=stencil_cell(i,i3,j3,k3)
                          blend=max(entropy_blend(left_cell),entropy_blend(right_cell))
                          delta_blend=blend-max(prior_blend(left_cell),prior_blend(right_cell))
                          flux(i,i3,j3,k3,:,axis)=delta_blend*(low_flux(i,i3,j3,k3,:,axis)-flux(i,i3,j3,k3,:,axis))
                          tmp(i,i3,j3,k3,:,axis)=delta_blend*(low_tmp(i,i3,j3,k3,:,axis)-tmp(i,i3,j3,k3,:,axis))
                       enddo
                    enddo
                 enddo
              enddo
           enddo
        endif
     else if(entropy_pass==2)then
        return
     endif
  endif

  !--------------------------------------
  ! Conservative update at level ilevel
  !--------------------------------------
#ifndef OMP_TEST
!$omp flush
!$omp critical (godunov)
#endif
  do idim=1,ndim
     i0=0; j0=0; k0=0
     if(idim==1)i0=1
     if(idim==2)j0=1
     if(idim==3)k0=1
     do k2=k2min,k2max
     do j2=j2min,j2max
     do i2=i2min,i2max
        ind_son=1+i2+2*j2+4*k2
        do i=1,ngrid
           ind_cell(i)=ICELL_OF(ind_grid(i),ind_son)
        end do
        i3=1+i2
        j3=1+j2
        k3=1+k2
        ! Update conservative variables new state vector
        do ivar=1,nvar
           do i=1,ngrid
              unew(ind_cell(i),ivar)=unew(ind_cell(i),ivar)+ &
                   & (flux(i,i3   ,j3   ,k3   ,ivar,idim) &
                   & -flux(i,i3+i0,j3+j0,k3+k0,ivar,idim))
           end do
        end do
        if(pressure_fix)then
        ! Update velocity divergence
        do i=1,ngrid
           divu(ind_cell(i))=divu(ind_cell(i))+ &
                & (tmp(i,i3   ,j3   ,k3   ,1,idim) &
                & -tmp(i,i3+i0,j3+j0,k3+k0,1,idim))
        end do
        ! Update internal energy
        do i=1,ngrid
           enew(ind_cell(i))=enew(ind_cell(i))+ &
                & (tmp(i,i3   ,j3   ,k3   ,2,idim) &
                & -tmp(i,i3+i0,j3+j0,k3+k0,2,idim))
        end do
        end if
     end do
     end do
     end do
  end do

  if(entropy_pass==1)then
     do i=1,ngrid
        do axis=1,3
           do side=0,1
              if(morton_nbor_grid(ind_grid(i),ilevel,2*axis-1+side)/=0)cycle
              cell=morton_nbor_cell(ind_grid(i),ilevel,2*axis-1+side)
              offset=2
              offset(axis)=1
              do k3=1,offset(3)
                 do j3=1,offset(2)
                    do i3=1,offset(1)
                       position=[i3,j3,k3]
                       position(axis)=1+side
                       left_cell=stencil_cell(i,position(1),position(2),position(3))
                       if(son(left_cell)/=0)cycle
                       incoming_bound(cell)=min(incoming_bound(cell),entropy_bound(left_cell))
                    enddo
                 enddo
              enddo
           enddo
        enddo
     enddo
  endif

  !--------------------------------------
  ! Conservative update at level ilevel-1
  !--------------------------------------
  if (present(sbuf)) then
     ! Scatter buffer path: accumulate per-grid L-1 contributions
     do i=1,ngrid
        do idim=1,ndim
           i0=0; j0=0; k0=0
           if(idim==1)i0=1
           if(idim==2)j0=1
           if(idim==3)k0=1

           ! Left boundary
           igridn_tmp = morton_nbor_grid(ind_grid(i),ilevel,2*idim-1)
           if (igridn_tmp==0) then
              icell_nbor = morton_nbor_cell(ind_grid(i),ilevel,2*idim-1)
              acc_unew(1:nvar) = 0.0d0
              acc_ddivu = 0.0d0; acc_denew = 0.0d0
              do k3=k3min,k3max-k0
              do j3=j3min,j3max-j0
              do i3=i3min,i3max-i0
                 do ivar=1,nvar
                    acc_unew(ivar) = acc_unew(ivar) &
                         & - flux(i,i3,j3,k3,ivar,idim)*oneontwotondim
                 end do
                 if(pressure_fix)then
                    acc_ddivu = acc_ddivu - tmp(i,i3,j3,k3,1,idim)*oneontwotondim
                    acc_denew = acc_denew - tmp(i,i3,j3,k3,2,idim)*oneontwotondim
                 end if
              end do
              end do
              end do
              sbuf%count = sbuf%count + 1
              idx = sbuf%count
              if (idx > sbuf%capacity) call scatter_buf_grow(sbuf)
              sbuf%icell(idx) = icell_nbor
              sbuf%dunew(idx, 1:nvar) = acc_unew(1:nvar)
              if(pressure_fix) then
                 sbuf%ddivu(idx) = acc_ddivu
                 sbuf%denew(idx) = acc_denew
              end if
           end if

           ! Right boundary
           igridn_tmp = morton_nbor_grid(ind_grid(i),ilevel,2*idim)
           if (igridn_tmp==0) then
              icell_nbor = morton_nbor_cell(ind_grid(i),ilevel,2*idim)
              acc_unew(1:nvar) = 0.0d0
              acc_ddivu = 0.0d0; acc_denew = 0.0d0
              do k3=k3min+k0,k3max
              do j3=j3min+j0,j3max
              do i3=i3min+i0,i3max
                 do ivar=1,nvar
                    acc_unew(ivar) = acc_unew(ivar) &
                         & + flux(i,i3+i0,j3+j0,k3+k0,ivar,idim)*oneontwotondim
                 end do
                 if(pressure_fix)then
                    acc_ddivu = acc_ddivu + tmp(i,i3+i0,j3+j0,k3+k0,1,idim)*oneontwotondim
                    acc_denew = acc_denew + tmp(i,i3+i0,j3+j0,k3+k0,2,idim)*oneontwotondim
                 end if
              end do
              end do
              end do
              sbuf%count = sbuf%count + 1
              idx = sbuf%count
              if (idx > sbuf%capacity) call scatter_buf_grow(sbuf)
              sbuf%icell(idx) = icell_nbor
              sbuf%dunew(idx, 1:nvar) = acc_unew(1:nvar)
              if(pressure_fix) then
                 sbuf%ddivu(idx) = acc_ddivu
                 sbuf%denew(idx) = acc_denew
              end if
           end if

        end do
     end do
  else
     ! Fallback: original critical section path (outer critical already held)
     do idim=1,ndim
        i0=0; j0=0; k0=0
        if(idim==1)i0=1
        if(idim==2)j0=1
        if(idim==3)k0=1
        nb_noneigh=0
        do i=1,ngrid
           igridn_tmp = morton_nbor_grid(ind_grid(i),ilevel,2*idim-1)
           if (igridn_tmp==0) then
              nb_noneigh = nb_noneigh + 1
              ind_buffer(nb_noneigh) = morton_nbor_cell(ind_grid(i),ilevel,2*idim-1)
              ind_cell(nb_noneigh) = i
           end if
        end do
        nb_noneigh2=0
        do i=1,ngrid
           igridn_tmp = morton_nbor_grid(ind_grid(i),ilevel,2*idim)
           if (igridn_tmp==0) then
              nb_noneigh2 = nb_noneigh2 + 1
              ind_buffer2(nb_noneigh2) = morton_nbor_cell(ind_grid(i),ilevel,2*idim)
              ind_cell2(nb_noneigh2) = i
           end if
        end do
        do ivar=1,nvar
           do k3=k3min,k3max-k0
           do j3=j3min,j3max-j0
           do i3=i3min,i3max-i0
              do i=1,nb_noneigh
                 unew(ind_buffer(i),ivar)=unew(ind_buffer(i),ivar) &
                      & -flux(ind_cell(i),i3,j3,k3,ivar,idim)*oneontwotondim
              end do
           end do
           end do
           end do
           do k3=k3min+k0,k3max
           do j3=j3min+j0,j3max
           do i3=i3min+i0,i3max
              do i=1,nb_noneigh2
                 unew(ind_buffer2(i),ivar)=unew(ind_buffer2(i),ivar) &
                      & +flux(ind_cell2(i),i3+i0,j3+j0,k3+k0,ivar,idim)*oneontwotondim
              end do
           end do
           end do
           end do
        end do
        if(pressure_fix)then
           do k3=k3min,k3max-k0
           do j3=j3min,j3max-j0
           do i3=i3min,i3max-i0
              do i=1,nb_noneigh
                 divu(ind_buffer(i))=divu(ind_buffer(i)) &
                      & -tmp(ind_cell(i),i3,j3,k3,1,idim)*oneontwotondim
              end do
           end do
           end do
           end do
           do k3=k3min+k0,k3max
           do j3=j3min+j0,j3max
           do i3=i3min+i0,i3max
              do i=1,nb_noneigh2
                 divu(ind_buffer2(i))=divu(ind_buffer2(i)) &
                      & +tmp(ind_cell2(i),i3+i0,j3+j0,k3+k0,1,idim)*oneontwotondim
              end do
           end do
           end do
           end do
           do k3=k3min,k3max-k0
           do j3=j3min,j3max-j0
           do i3=i3min,i3max-i0
              do i=1,nb_noneigh
                 enew(ind_buffer(i))=enew(ind_buffer(i)) &
                      & -tmp(ind_cell(i),i3,j3,k3,2,idim)*oneontwotondim
              end do
           end do
           end do
           end do
           do k3=k3min+k0,k3max
           do j3=j3min+j0,j3max
           do i3=i3min+i0,i3max
              do i=1,nb_noneigh2
                 enew(ind_buffer2(i))=enew(ind_buffer2(i)) &
                      & +tmp(ind_cell2(i),i3+i0,j3+j0,k3+k0,2,idim)*oneontwotondim
              end do
           end do
           end do
           end do
        end if
     end do
  end if
#ifndef OMP_TEST
!$omp flush
!$omp end critical (godunov)
#endif


contains
  function face_increment(face,l,ix,iy,iz) result(delta)
    real(dp),intent(in)::face(nvector,if1:if2,jf1:jf2,kf1:kf2,nvar,ndim)
    integer,intent(in)::l,ix,iy,iz
    real(dp)::delta(5)
    delta=(face(l,ix,iy,iz,1:5,1)-face(l,ix+1,iy,iz,1:5,1)) &
         +(face(l,ix,iy,iz,1:5,2)-face(l,ix,iy+1,iz,1:5,2)) &
         +(face(l,ix,iy,iz,1:5,3)-face(l,ix,iy,iz+1,1:5,3))
  end function face_increment

  real(dp) function refine_blend(l,center,c) result(fraction)
    integer,intent(in)::l,center(3),c
    real(dp)::d_flux(5,6),adjacent(6),candidate(5),current
    real(dp)::lower,upper,mid,delta
    integer::neighbor(3),face(3),direction,side,j,iteration
    current=prior_blend(c)
    do direction=1,3
       do side=0,1
          j=2*direction-1+side
          neighbor=center
          neighbor(direction)=neighbor(direction)+2*side-1
          adjacent(j)=prior_blend(stencil_cell(l,neighbor(1),neighbor(2),neighbor(3)))
          face=center
          face(direction)=face(direction)+side
          d_flux(:,j)=(1-2*side)*(low_flux(l,face(1),face(2),face(3),1:5,direction) &
               -flux(l,face(1),face(2),face(3),1:5,direction))
       enddo
    enddo
    lower=current
    do
       ! Within each interval between neighbor coefficients all face
       ! coefficients, and therefore the candidate state, are affine.
       upper=minval(adjacent,mask=adjacent>lower)
       upper=min(upper,1._dp)
       candidate=unew(c,1:5)
       do j=1,6
          delta=max(upper,adjacent(j))-max(current,adjacent(j))
          candidate=candidate+delta*d_flux(:,j)
       enddo
       if(entropy_interior(candidate,entropy_bound(c)))exit
       if(upper==1._dp)then
          ! Let the final assembled state decide if the endpoint is
          ! admissible within roundoff. Avoid using negative coefficients.
          fraction=upper
          return
       endif
       lower=upper
    enddo
    do iteration=1,40
       mid=(lower+upper)*.5_dp
       candidate=unew(c,1:5)
       do j=1,6
          delta=max(mid,adjacent(j))-max(current,adjacent(j))
          candidate=candidate+delta*d_flux(:,j)
       enddo
       if(entropy_interior(candidate,entropy_bound(c)))then
          upper=mid
       else
          lower=mid
       endif
    enddo
    fraction=upper
  end function refine_blend

  logical function any_incident_blend(l,ix,iy,iz) result(needed)
    integer,intent(in)::l,ix,iy,iz
    needed=entropy_blend(stencil_cell(l,ix,iy,iz))>0._dp.or. &
           entropy_blend(stencil_cell(l,ix-1,iy,iz))>0._dp.or. &
           entropy_blend(stencil_cell(l,ix+1,iy,iz))>0._dp.or. &
           entropy_blend(stencil_cell(l,ix,iy-1,iz))>0._dp.or. &
           entropy_blend(stencil_cell(l,ix,iy+1,iz))>0._dp.or. &
           entropy_blend(stencil_cell(l,ix,iy,iz-1))>0._dp.or. &
           entropy_blend(stencil_cell(l,ix,iy,iz+1))>0._dp
  end function any_incident_blend
end subroutine godfine1
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine gather_five_point_outer(ilevel,ind_grid,uouter,ngrid,complete)
  use amr_commons
  use hydro_commons
  use hydro_parameters
  use morton_hash
#include "amr_index.h"
  implicit none

  integer,intent(in)::ilevel,ngrid
  integer,dimension(1:nvector),intent(in)::ind_grid
  real(dp),dimension(1:nvector,1:2,0:3,0:3,1:nvar,1:ndim),intent(out)::uouter
  logical,intent(out)::complete

  integer::l,idim,iside,it1,it2,ivar
  integer::ox,oy,oz,ix,iy,iz,igrid_nbor,ind_son,icell
  integer::off1,off2,bit1,bit2
  integer,dimension(1:nvector,-2:2,-2:2,-2:2)::gtab

  complete=.true.

  ! Every slab entry below reaches its neighbor grid by a chained walk of
  ! x steps, then y steps, then z steps, each stopping at a missing link.
  ! Many entries share walk prefixes, so compute each chained offset once
  ! per grid instead of re-walking it for all 96 (idim,iside,it1,it2)
  ! combinations.  Only offsets on the needed lattice are filled; the walk
  ! order and the stop-at-zero guards match the original per-entry walks
  ! exactly.  A missing final grid in the supported uniform/periodic
  ! configuration is reported as fatal by the caller.
  gtab=0
  do l=1,ngrid
     gtab(l,0,0,0)=ind_grid(l)
     gtab(l, 1,0,0)=chain_nbor(gtab(l, 0,0,0),2)
     gtab(l, 2,0,0)=chain_nbor(gtab(l, 1,0,0),2)
     gtab(l,-1,0,0)=chain_nbor(gtab(l, 0,0,0),1)
     gtab(l,-2,0,0)=chain_nbor(gtab(l,-1,0,0),1)
     do ox=-2,2
        gtab(l,ox, 1,0)=chain_nbor(gtab(l,ox, 0,0),4)
        gtab(l,ox,-1,0)=chain_nbor(gtab(l,ox, 0,0),3)
        if(abs(ox)<=1)then
           gtab(l,ox, 2,0)=chain_nbor(gtab(l,ox, 1,0),4)
           gtab(l,ox,-2,0)=chain_nbor(gtab(l,ox,-1,0),3)
        end if
     end do
     do oy=-2,2
        do ox=-2,2
           if(abs(ox)==2.and.abs(oy)==2)cycle
           gtab(l,ox,oy, 1)=chain_nbor(gtab(l,ox,oy, 0),6)
           gtab(l,ox,oy,-1)=chain_nbor(gtab(l,ox,oy, 0),5)
           if(abs(ox)<=1.and.abs(oy)<=1)then
              gtab(l,ox,oy, 2)=chain_nbor(gtab(l,ox,oy, 1),6)
              gtab(l,ox,oy,-2)=chain_nbor(gtab(l,ox,oy,-1),5)
           end if
        end do
     end do
  end do

  do idim=1,ndim
     do iside=1,2
        do it2=0,3
           select case(it2)
           case(0); off2=-1; bit2=1
           case(1); off2= 0; bit2=0
           case(2); off2= 0; bit2=1
           case(3); off2= 1; bit2=0
           end select
           do it1=0,3
              select case(it1)
              case(0); off1=-1; bit1=1
              case(1); off1= 0; bit1=0
              case(2); off1= 0; bit1=1
              case(3); off1= 1; bit1=0
              end select

              select case(idim)
              case(1)
                 if(iside==1)then
                    ox=-2; ix=1
                 else
                    ox= 2; ix=0
                 end if
                 oy=off1; iy=bit1; oz=off2; iz=bit2
              case(2)
                 ox=off1; ix=bit1
                 if(iside==1)then
                    oy=-2; iy=1
                 else
                    oy= 2; iy=0
                 end if
                 oz=off2; iz=bit2
              case(3)
                 ox=off1; ix=bit1; oy=off2; iy=bit2
                 if(iside==1)then
                    oz=-2; iz=1
                 else
                    oz= 2; iz=0
                 end if
              end select

              do l=1,ngrid
                 igrid_nbor=gtab(l,ox,oy,oz)

                 if(igrid_nbor>0)then
                    ind_son=1+ix+2*iy+4*iz
                    icell=ICELL_OF(igrid_nbor,ind_son)
                    do ivar=1,nvar
                       uouter(l,iside,it1,it2,ivar,idim)=uold(icell,ivar)
                    end do
                 else
                    complete=.false.
                 end if
              end do
           end do
        end do
     end do
  end do

contains

  function chain_nbor(g,face) result(gn)
    integer,intent(in)::g,face
    integer::gn
    if(g>0)then
       gn=morton_nbor_grid(g,ilevel,face)
    else
       gn=0
    end if
  end function chain_nbor

end subroutine gather_five_point_outer
#ifdef HYDRO_CUDA
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine godunov_fine_hybrid(ilevel, ncache)
  use omp_lib
  use amr_commons
  use hydro_commons
  use hydro_parameters
  use poisson_commons
  use hydro_hybrid_commons
  use iso_c_binding, only: c_int, c_long_long, c_loc
  use cuda_commons
  use hydro_cuda_interface
  implicit none
  integer, intent(in) :: ilevel, ncache
  !-------------------------------------------------------------------
  ! Dynamic hybrid CPU/GPU dispatcher for Godunov solver.
  ! GPU-gather path: upload mesh once, send stencil indices to GPU,
  ! GPU does gather + compute + scatter_reduce, D2H compact output.
  !-------------------------------------------------------------------
  integer :: tid, nthreads, stream_slot, igrid, ngrid
  integer :: it, i, ic, ivar, irc
  integer(kind=8) :: t_start, t_now, clock_rate
  integer(c_long_long) :: ncell_total
  logical :: mesh_on_gpu

  call system_clock(count_rate=clock_rate)

  ! First-call initialization (serial)
  if (hybrid_max_threads == 0) then
     nthreads = 1
     !$ nthreads = omp_get_max_threads()
     hybrid_max_threads = nthreads
     allocate(scatter_bufs(0:nthreads-1))
     do it = 0, nthreads-1
        call scatter_buf_init(scatter_bufs(it), SBUF_INIT_CAP, nvar)
     end do
     allocate(gpu_states(0:max(cuda_n_streams,1)-1))
  end if

  n_hybrid_calls = n_hybrid_calls + 1

  if(myid==1 .and. n_hybrid_calls<=3) then
     write(*,*) 'HYBRID_ENTRY: call=',n_hybrid_calls,' gpu_hydro=',gpu_hydro, &
          ' ilevel=',ilevel,' ncache=',ncache
  end if

  ! Reset scatter buffer counts (serial)
  do it = 0, hybrid_max_threads-1
     scatter_bufs(it)%count = 0
  end do

  ! Upload mesh arrays to GPU (serial, once per godunov_fine call)
  call system_clock(t_start)
  if(gpu_hydro) then
     ncell_total = int(ncoarse, c_long_long) + int(twotondim, c_long_long) * int(ngridmax, c_long_long)
     call cuda_mesh_upload_f(uold, f, son, ncell_total, int(nvar, c_int), int(ndim, c_int), poisson)
     mesh_on_gpu = (cuda_mesh_is_ready_c() == 1)
     if(myid==1 .and. n_hybrid_calls<=3) then
        write(*,*) 'MESH_DIAG: on_gpu=',mesh_on_gpu,' ncell=',ncell_total, &
             ' ngm=',ngridmax,' pool=',cuda_pool_is_initialized_c()
     end if
  else
     mesh_on_gpu = .false.
  end if
  call system_clock(t_now)
  acc_mesh_upload = acc_mesh_upload + dble(t_now - t_start) / dble(clock_rate)

  call system_clock(t_start)  ! OMP total timer
  !$omp parallel private(tid, stream_slot, igrid, ngrid)
  tid = 0
  !$ tid = omp_get_thread_num()
  if (mesh_on_gpu) then
     stream_slot = int(cuda_acquire_stream_c())
  else
     stream_slot = -1  ! GPU mesh allocation failed, fall back to CPU
  end if

  ! Ensure GPU state allocated (lazy, per-stream-slot)
  if (stream_slot >= 0) then
     if (.not. allocated(gpu_states(stream_slot)%super_stencil_idx)) then
        allocate(gpu_states(stream_slot)%super_stencil_idx(1:HYBRID_SUPER_SIZE,iu1:iu2,ju1:ju2,ku1:ku2))
        allocate(gpu_states(stream_slot)%super_stencil_grav(1:HYBRID_SUPER_SIZE,iu1:iu2,ju1:ju2,ku1:ku2))
        allocate(gpu_states(stream_slot)%super_interp_vals(1:nvar,1:INTERP_INIT_CAP))
        gpu_states(stream_slot)%interp_cap = INTERP_INIT_CAP
        allocate(gpu_states(stream_slot)%super_add_unew(1:HYBRID_SUPER_SIZE,1:8,1:nvar))
        allocate(gpu_states(stream_slot)%super_add_lm1(1:HYBRID_SUPER_SIZE,1:6,1:nvar))
        allocate(gpu_states(stream_slot)%super_add_divu_l(1:HYBRID_SUPER_SIZE,1:8))
        allocate(gpu_states(stream_slot)%super_add_enew_l(1:HYBRID_SUPER_SIZE,1:8))
        allocate(gpu_states(stream_slot)%super_add_divu_lm1(1:HYBRID_SUPER_SIZE,1:6))
        allocate(gpu_states(stream_slot)%super_add_enew_lm1(1:HYBRID_SUPER_SIZE,1:6))
        allocate(gpu_states(stream_slot)%super_ind_grid(1:HYBRID_SUPER_SIZE))
        ! Pin stencil index buffers for fast H2D DMA
        call pin_4d_int(gpu_states(stream_slot)%super_stencil_idx)
        call pin_4d_int(gpu_states(stream_slot)%super_stencil_grav)
        ! Pin D2H buffers
        call pin_3d_dp(gpu_states(stream_slot)%super_add_unew)
        call pin_3d_dp(gpu_states(stream_slot)%super_add_lm1)
        ! Run bandwidth test once on first allocation
        !$omp critical (bwtest)
        if (n_hybrid_calls == 1) call cuda_h2d_bandwidth_test_c()
        !$omp end critical (bwtest)
     end if
     gpu_states(stream_slot)%off = 0
     gpu_states(stream_slot)%super_n_interp = 0
  end if

  !$omp do schedule(dynamic)
  do igrid = 1, ncache, nvector
     ngrid = MIN(nvector, ncache - igrid + 1)
     if (stream_slot >= 0) then
        call hybrid_gpu_stencil_batch(gpu_states(stream_slot), ilevel, igrid, ngrid, &
             scatter_bufs(tid), stream_slot)
     else
        call hybrid_cpu_process_batch(ilevel, igrid, ngrid, scatter_bufs(tid))
     end if
  end do
  !$omp end do nowait

  ! GPU threads: flush remaining super buffer
  if (stream_slot >= 0) then
     if (gpu_states(stream_slot)%off > 0) then
        call hybrid_gpu_gather_flush_scatter(gpu_states(stream_slot), stream_slot, &
             ilevel, scatter_bufs(tid))
     end if
     call cuda_release_stream_c(int(stream_slot, c_int))
  end if
  !$omp end parallel
  call system_clock(t_now)
  acc_omp_total = acc_omp_total + dble(t_now - t_start) / dble(clock_rate)

  ! Serial merge of L-1 scatter buffers
  call system_clock(t_start)
  do it = 0, hybrid_max_threads-1
     do i = 1, scatter_bufs(it)%count
        ic = scatter_bufs(it)%icell(i)
        do ivar = 1, nvar
           unew(ic, ivar) = unew(ic, ivar) + scatter_bufs(it)%dunew(i, ivar)
        end do
        if (pressure_fix) then
           divu(ic) = divu(ic) + scatter_bufs(it)%ddivu(i)
           enew(ic) = enew(ic) + scatter_bufs(it)%denew(i)
        end if
     end do
     scatter_bufs(it)%count = 0
  end do
  call system_clock(t_now)
  acc_merge = acc_merge + dble(t_now - t_start) / dble(clock_rate)

  ! Print timing at last step
  if (nstep >= nstepmax .and. myid == 1) then
     write(*,'(A)') ' === Hybrid CPU/GPU timing ==='
     write(*,'(A,F8.3,A)') '   mesh upload : ', acc_mesh_upload, ' s'
     write(*,'(A,F8.3,A)') '   OMP total   : ', acc_omp_total, ' s'
     write(*,'(A,F8.3,A)') '   gather      : ', acc_gather, ' s'
     write(*,'(A,F8.3,A)') '   GPU compute : ', acc_gpu, ' s'
     write(*,'(A,F8.3,A)') '   L scatter   : ', acc_scatter_l, ' s'
     write(*,'(A,F8.3,A)') '   L-1 merge   : ', acc_merge, ' s'
     write(*,'(A,I6)') '   hybrid calls: ', n_hybrid_calls
     write(*,'(A,I6)') '   GPU flushes : ', n_gpu_flushes
     write(*,'(A,I6)') '   CPU batches : ', n_cpu_batches
     call hydro_cuda_profile_report_c()
  end if

end subroutine godunov_fine_hybrid
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine hybrid_cpu_process_batch(ilevel, igrid_start, ngrid, sbuf)
  use amr_commons
  use hydro_commons
  use hydro_godunov_workspace, only: u1,u2,uloc,uouter,flux,ensure_godunov_workspace
  use hydro_parameters
  use poisson_commons
  use morton_hash
  use hydro_hybrid_commons
#include "amr_index.h"
  implicit none
  integer, intent(in) :: ilevel, igrid_start, ngrid
  type(scatter_buf_t), intent(inout) :: sbuf
  !-------------------------------------------------------------------
  ! CPU path: gather + unsplit + scatter.
  ! Level L scatter: direct to unew (conflict-free, no critical).
  ! Level L-1 scatter: pre-summed entries appended to per-thread buffer.
  !-------------------------------------------------------------------
  integer ,dimension(1:nvector)::ind_grid
  integer ,dimension(1:nvector,1:threetondim     )::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim       )::nbors_father_grids
  integer ,dimension(1:nvector,0:twondim         )::ibuffer_father
  real(dp),dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2,1:ndim)::gloc
  real(dp),dimension(1:nvector,if1:if2,jf1:jf2,kf1:kf2,1:2,1:ndim)::tmp
  logical ,dimension(1:nvector,iu1:iu2,ju1:ju2,ku1:ku2)::ok
  integer ,dimension(1:nvector)::igrid_nbor,ind_cell,ind_buffer,ind_exist,ind_nexist

  integer :: i,j,ivar,idim,ind_son,ind_father,nbuffer,nexist
  integer :: i0,j0,k0,i1,j1,k1,i2,j2,k2,i3,j3,k3,nx_loc
  integer :: igridn_tmp, icell_nbor, idx
  integer :: i1min,i1max,j1min,j1max,k1min,k1max
  integer :: i2min,i2max,j2min,j2max,k2min,k2max
  integer :: i3min,i3max,j3min,j3max,k3min,k3max
  real(dp) :: dx,scale,oneontwotondim
  real(dp) :: acc_unew(1:nvar), acc_ddivu, acc_denew

  call ensure_godunov_workspace()
  gloc = 0.0d0

  do i=1,ngrid
     ind_grid(i) = active(ilevel)%igrid(igrid_start+i-1)
  end do

  oneontwotondim = 1.d0/dble(twotondim)
  nx_loc = icoarse_max-icoarse_min+1
  scale = boxlen/dble(nx_loc)
  dx = 0.5D0**ilevel*scale

  ! Integer constants
  i1min=0; i1max=0; i2min=0; i2max=0; i3min=1; i3max=1
  j1min=0; j1max=0; j2min=0; j2max=0; j3min=1; j3max=1
  k1min=0; k1max=0; k2min=0; k2max=0; k3min=1; k3max=1
  if(ndim>0)then
     i1max=2; i2max=1; i3max=2
  end if
  if(ndim>1)then
     j1max=2; j2max=1; j3max=2
  end if
  if(ndim>2)then
     k1max=2; k2max=1; k3max=2
  end if

  !------------------------------------------
  ! Gather 3^ndim neighboring father cells
  !------------------------------------------
  do i=1,ngrid
     ind_cell(i) = father(ind_grid(i))
  end do
  call get3cubefather(ind_cell,nbors_father_cells,nbors_father_grids,ngrid,ilevel)

  !---------------------------
  ! Gather 6x6x6 cells stencil
  !---------------------------
  do k1=k1min,k1max
  do j1=j1min,j1max
  do i1=i1min,i1max

     nbuffer=0
     nexist=0
     ind_father=1+i1+3*j1+9*k1
     do i=1,ngrid
        igrid_nbor(i) = son(nbors_father_cells(i,ind_father))
        if(igrid_nbor(i)>0) then
           nexist=nexist+1
           ind_exist(nexist)=i
        else
           nbuffer=nbuffer+1
           ind_nexist(nbuffer)=i
           ind_buffer(nbuffer)=nbors_father_cells(i,ind_father)
        end if
     end do

     if(nbuffer>0)then
        call getnborfather(ind_buffer,ibuffer_father,nbuffer,ilevel)
        do j=0,twondim
           do ivar=1,nvar
              do i=1,nbuffer
                 u1(i,j,ivar)=uold(ibuffer_father(i,j),ivar)
              end do
           end do
        end do
        call interpol_hydro(u1,u2,nbuffer)
     endif

     do k2=k2min,k2max
     do j2=j2min,j2max
     do i2=i2min,i2max

        ind_son=1+i2+2*j2+4*k2
        do i=1,nexist
           ind_cell(i)=ICELL_OF(igrid_nbor(ind_exist(i)),ind_son)
        end do

        i3=1; j3=1; k3=1
        if(ndim>0)i3=1+2*(i1-1)+i2
        if(ndim>1)j3=1+2*(j1-1)+j2
        if(ndim>2)k3=1+2*(k1-1)+k2

        do ivar=1,nvar
           do i=1,nexist
              uloc(ind_exist(i),i3,j3,k3,ivar)=uold(ind_cell(i),ivar)
           end do
           do i=1,nbuffer
              uloc(ind_nexist(i),i3,j3,k3,ivar)=u2(i,ind_son,ivar)
           end do
        end do

        if(poisson)then
           do idim=1,ndim
              do i=1,nexist
                 gloc(ind_exist(i),i3,j3,k3,idim)=f(ind_cell(i),idim)
              end do
              do i=1,nbuffer
                 gloc(ind_nexist(i),i3,j3,k3,idim)=f(ibuffer_father(i,0),idim)
              end do
           end do
        end if

        do i=1,nexist
           ok(ind_exist(i),i3,j3,k3)=son(ind_cell(i))>0
        end do
        do i=1,nbuffer
           ok(ind_nexist(i),i3,j3,k3)=.false.
        end do

     end do
     end do
     end do

  end do
  end do
  end do

  !-----------------------------------------------
  ! Compute flux using second-order Godunov method
  !-----------------------------------------------
  call unsplit(uloc,gloc,flux,tmp,dx,dx,dx,dtnew(ilevel),ngrid,uouter)

  !------------------------------------------------
  ! Reset flux along direction at refined interface
  !------------------------------------------------
  do idim=1,ndim
     i0=0; j0=0; k0=0
     if(idim==1)i0=1
     if(idim==2)j0=1
     if(idim==3)k0=1
     do k3=k3min,k3max+k0
     do j3=j3min,j3max+j0
     do i3=i3min,i3max+i0
        do ivar=1,nvar
           do i=1,ngrid
              if(ok(i,i3-i0,j3-j0,k3-k0) .or. ok(i,i3,j3,k3))then
                 flux(i,i3,j3,k3,ivar,idim)=0.0d0
              end if
           end do
        end do
        if(pressure_fix)then
        do ivar=1,2
           do i=1,ngrid
              if(ok(i,i3-i0,j3-j0,k3-k0) .or. ok(i,i3,j3,k3))then
                 tmp (i,i3,j3,k3,ivar,idim)=0.0d0
              end if
           end do
        end do
        end if
     end do
     end do
     end do
  end do

  !--------------------------------------
  ! Level L scatter (direct, conflict-free)
  !--------------------------------------
  do idim=1,ndim
     i0=0; j0=0; k0=0
     if(idim==1)i0=1
     if(idim==2)j0=1
     if(idim==3)k0=1
     do k2=k2min,k2max
     do j2=j2min,j2max
     do i2=i2min,i2max
        ind_son=1+i2+2*j2+4*k2
        do i=1,ngrid
           ind_cell(i)=ICELL_OF(ind_grid(i),ind_son)
        end do
        i3=1+i2
        j3=1+j2
        k3=1+k2
        do ivar=1,nvar
           do i=1,ngrid
              unew(ind_cell(i),ivar)=unew(ind_cell(i),ivar)+ &
                   & (flux(i,i3   ,j3   ,k3   ,ivar,idim) &
                   & -flux(i,i3+i0,j3+j0,k3+k0,ivar,idim))
           end do
        end do
        if(pressure_fix)then
        do i=1,ngrid
           divu(ind_cell(i))=divu(ind_cell(i))+ &
                & (tmp(i,i3   ,j3   ,k3   ,1,idim) &
                & -tmp(i,i3+i0,j3+j0,k3+k0,1,idim))
        end do
        do i=1,ngrid
           enew(ind_cell(i))=enew(ind_cell(i))+ &
                & (tmp(i,i3   ,j3   ,k3   ,2,idim) &
                & -tmp(i,i3+i0,j3+j0,k3+k0,2,idim))
        end do
        end if
     end do
     end do
     end do
  end do

  !--------------------------------------
  ! Level L-1 scatter (to per-thread buffer)
  !--------------------------------------
  do i=1,ngrid
     do idim=1,ndim
        i0=0; j0=0; k0=0
        if(idim==1)i0=1
        if(idim==2)j0=1
        if(idim==3)k0=1

        ! Left boundary
        igridn_tmp = morton_nbor_grid(ind_grid(i),ilevel,2*idim-1)
        if (igridn_tmp==0) then
           icell_nbor = morton_nbor_cell(ind_grid(i),ilevel,2*idim-1)
           acc_unew(1:nvar) = 0.0d0
           acc_ddivu = 0.0d0; acc_denew = 0.0d0
           do k3=k3min,k3max-k0
           do j3=j3min,j3max-j0
           do i3=i3min,i3max-i0
              do ivar=1,nvar
                 acc_unew(ivar) = acc_unew(ivar) &
                      & - flux(i,i3,j3,k3,ivar,idim)*oneontwotondim
              end do
              if(pressure_fix)then
                 acc_ddivu = acc_ddivu - tmp(i,i3,j3,k3,1,idim)*oneontwotondim
                 acc_denew = acc_denew - tmp(i,i3,j3,k3,2,idim)*oneontwotondim
              end if
           end do
           end do
           end do
           sbuf%count = sbuf%count + 1
           idx = sbuf%count
           if (idx > sbuf%capacity) call scatter_buf_grow(sbuf)
           sbuf%icell(idx) = icell_nbor
           sbuf%dunew(idx, 1:nvar) = acc_unew(1:nvar)
           if(pressure_fix) then
              sbuf%ddivu(idx) = acc_ddivu
              sbuf%denew(idx) = acc_denew
           end if
        end if

        ! Right boundary
        igridn_tmp = morton_nbor_grid(ind_grid(i),ilevel,2*idim)
        if (igridn_tmp==0) then
           icell_nbor = morton_nbor_cell(ind_grid(i),ilevel,2*idim)
           acc_unew(1:nvar) = 0.0d0
           acc_ddivu = 0.0d0; acc_denew = 0.0d0
           do k3=k3min+k0,k3max
           do j3=j3min+j0,j3max
           do i3=i3min+i0,i3max
              do ivar=1,nvar
                 acc_unew(ivar) = acc_unew(ivar) &
                      & + flux(i,i3+i0,j3+j0,k3+k0,ivar,idim)*oneontwotondim
              end do
              if(pressure_fix)then
                 acc_ddivu = acc_ddivu + tmp(i,i3+i0,j3+j0,k3+k0,1,idim)*oneontwotondim
                 acc_denew = acc_denew + tmp(i,i3+i0,j3+j0,k3+k0,2,idim)*oneontwotondim
              end if
           end do
           end do
           end do
           sbuf%count = sbuf%count + 1
           idx = sbuf%count
           if (idx > sbuf%capacity) call scatter_buf_grow(sbuf)
           sbuf%icell(idx) = icell_nbor
           sbuf%dunew(idx, 1:nvar) = acc_unew(1:nvar)
           if(pressure_fix) then
              sbuf%ddivu(idx) = acc_ddivu
              sbuf%denew(idx) = acc_denew
           end if
        end if

     end do
  end do

  !$omp atomic
  n_cpu_batches = n_cpu_batches + 1

end subroutine hybrid_cpu_process_batch
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine hybrid_gpu_stencil_batch(gstate, ilevel, igrid_start, ngrid, sbuf, stream_slot)
  use amr_commons
  use hydro_commons
  use hydro_parameters
  use poisson_commons
  use hydro_hybrid_commons
#include "amr_index.h"
  implicit none
  type(gpu_state_t), intent(inout) :: gstate
  integer, intent(in) :: ilevel, igrid_start, ngrid, stream_slot
  type(scatter_buf_t), intent(inout) :: sbuf
  !-------------------------------------------------------------------
  ! GPU-gather path: store stencil INDICES into super buffer instead
  ! of copying data. GPU will gather from mesh using these indices.
  ! For interpolated (coarse) cells, compute interpol_hydro on CPU and
  ! store result in interp_vals buffer, referenced by negative index.
  !-------------------------------------------------------------------
  integer ,dimension(1:nvector)::ind_grid_loc,igrid_nbor,ind_cell
  integer ,dimension(1:nvector)::ind_exist,ind_nexist,ind_buffer
  integer ,dimension(1:nvector,1:threetondim)::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim)::nbors_father_grids
  integer ,dimension(1:nvector,0:twondim)::ibuffer_father
  real(dp),dimension(1:nvector,0:twondim,1:nvar)::u1
  real(dp),dimension(1:nvector,1:twotondim,1:nvar)::u2

  integer :: off, i, j, ivar, ind_son, ind_father, nbuffer, nexist
  integer :: i1,j1,k1,i2,j2,k2,i3,j3,k3, cell_idx, n_interp_slot
  integer :: i1min,i1max,j1min,j1max,k1min,k1max
  integer :: i2min,i2max,j2min,j2max,k2min,k2max
  integer :: i3min,i3max,j3min,j3max,k3min,k3max
  integer(kind=8) :: t_start, t_now, clock_rate

  call system_clock(count_rate=clock_rate)
  call system_clock(t_start)

  off = gstate%off

  ! Integer constants
  i1min=0; i1max=0; i2min=0; i2max=0; i3min=1; i3max=1
  j1min=0; j1max=0; j2min=0; j2max=0; j3min=1; j3max=1
  k1min=0; k1max=0; k2min=0; k2max=0; k3min=1; k3max=1
  if(ndim>0)then
     i1max=2; i2max=1; i3max=2
  end if
  if(ndim>1)then
     j1max=2; j2max=1; j3max=2
  end if
  if(ndim>2)then
     k1max=2; k2max=1; k3max=2
  end if

  do i=1,ngrid
     ind_grid_loc(i) = active(ilevel)%igrid(igrid_start+i-1)
  end do

  ! Initialize stencil_grav to zero (default: no gravity)
  gstate%super_stencil_grav(off+1:off+ngrid,iu1:iu2,ju1:ju2,ku1:ku2) = 0

  ! Gather father cells
  do i=1,ngrid
     ind_cell(i) = father(ind_grid_loc(i))
  end do
  call get3cubefather(ind_cell,nbors_father_cells,nbors_father_grids,ngrid,ilevel)

  ! Build stencil index arrays for 6x6x6 cells
  do k1=k1min,k1max
  do j1=j1min,j1max
  do i1=i1min,i1max
     nbuffer=0
     nexist=0
     ind_father=1+i1+3*j1+9*k1
     do i=1,ngrid
        igrid_nbor(i)=son(nbors_father_cells(i,ind_father))
        if(igrid_nbor(i)>0)then
           nexist=nexist+1
           ind_exist(nexist)=i
        else
           nbuffer=nbuffer+1
           ind_nexist(nbuffer)=i
           ind_buffer(nbuffer)=nbors_father_cells(i,ind_father)
        end if
     end do

     ! Interpolate hydro variables for coarse cells (same as before)
     if(nbuffer>0)then
        call getnborfather(ind_buffer,ibuffer_father,nbuffer,ilevel)
        do j=0,twondim
           do ivar=1,nvar
              do i=1,nbuffer
                 u1(i,j,ivar)=uold(ibuffer_father(i,j),ivar)
              end do
           end do
        end do
        call interpol_hydro(u1,u2,nbuffer)
     endif

     do k2=k2min,k2max
     do j2=j2min,j2max
     do i2=i2min,i2max
        ind_son=1+i2+2*j2+4*k2
        i3=1; j3=1; k3=1
        if(ndim>0)i3=1+2*(i1-1)+i2
        if(ndim>1)j3=1+2*(j1-1)+j2
        if(ndim>2)k3=1+2*(k1-1)+k2

        ! Existing fine grids: store cell index (positive)
        do i=1,nexist
           cell_idx = ICELL_OF(igrid_nbor(ind_exist(i)),ind_son)
           gstate%super_stencil_idx(off+ind_exist(i),i3,j3,k3) = cell_idx
           if(poisson) gstate%super_stencil_grav(off+ind_exist(i),i3,j3,k3) = cell_idx
        end do

        ! Interpolated coarse cells: store interp values, negative index
        do i=1,nbuffer
           gstate%super_n_interp = gstate%super_n_interp + 1
           n_interp_slot = gstate%super_n_interp
           if (n_interp_slot > gstate%interp_cap) call grow_interp_vals(gstate, nvar)
           gstate%super_interp_vals(1:nvar, n_interp_slot) = u2(i, ind_son, 1:nvar)
           gstate%super_stencil_idx(off+ind_nexist(i),i3,j3,k3) = -n_interp_slot
           ! Gravity: straight injection from father cell
           if(poisson) gstate%super_stencil_grav(off+ind_nexist(i),i3,j3,k3) = ibuffer_father(i,0)
        end do

     end do
     end do
     end do
  end do
  end do
  end do

  ! Record grid indices
  gstate%super_ind_grid(off+1:off+ngrid) = ind_grid_loc(1:ngrid)
  gstate%off = off + ngrid

  call system_clock(t_now)
  !$omp atomic
  acc_gather = acc_gather + dble(t_now - t_start) / dble(clock_rate)

  ! Flush if buffer full
  if (gstate%off + nvector > HYBRID_SUPER_SIZE) then
     call hybrid_gpu_gather_flush_scatter(gstate, stream_slot, ilevel, sbuf)
  end if

end subroutine hybrid_gpu_stencil_batch
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine hybrid_gpu_gather_flush_scatter(gstate, stream_slot, ilevel, sbuf)
  use amr_commons
  use hydro_commons
  use hydro_parameters
  use morton_hash
  use hydro_hybrid_commons
  use iso_c_binding, only: c_int, c_double
  use cuda_commons
  use hydro_cuda_interface
#include "amr_index.h"
  implicit none
  type(gpu_state_t), intent(inout) :: gstate
  integer, intent(in) :: stream_slot, ilevel
  type(scatter_buf_t), intent(inout) :: sbuf
  !-------------------------------------------------------------------
  ! GPU-gather + scatter-reduce pipeline for accumulated super buffer.
  ! H2D: stencil indices (~7 MB) + interp_vals (tiny)
  ! GPU: gather from mesh → compute → scatter_reduce
  ! D2H: compact add_unew/add_lm1 (~5 MB)
  ! CPU applies results to unew/sbuf.
  !-------------------------------------------------------------------
  integer :: super_total, g, ig, ic, igridn_tmp, icell_nbor, idx
  integer :: ind_son, ivar, face
  integer :: nx_loc
  real(dp) :: dx, scale, dt_val
  integer(kind=8) :: t_start, t_now, clock_rate

  call system_clock(count_rate=clock_rate)

  super_total = gstate%off
  if (super_total == 0) return

  nx_loc = icoarse_max-icoarse_min+1
  scale = boxlen/dble(nx_loc)
  dx = 0.5D0**ilevel*scale

  ! GPU compute: H2D stencil idx → gather → 5 kernels + scatter_reduce → D2H compact
  call system_clock(t_start)
  call hydro_cuda_gather_reduce_async_f( &
       gstate%super_stencil_idx, gstate%super_stencil_grav, &
       gstate%super_interp_vals, &
       gstate%super_add_unew, gstate%super_add_lm1, &
       gstate%super_add_divu_l, gstate%super_add_enew_l, &
       gstate%super_add_divu_lm1, gstate%super_add_enew_lm1, &
       real(dx, c_double), real(dx, c_double), real(dx, c_double), &
       real(dtnew(ilevel), c_double), &
       int(super_total, c_int), int(HYBRID_SUPER_SIZE, c_int), &
       int(gstate%super_n_interp, c_int), int(stream_slot, c_int), pressure_fix)
  call hydro_cuda_gather_reduce_sync_f( &
       int(super_total, c_int), int(stream_slot, c_int))
  call hydro_cuda_profile_accumulate_c(int(stream_slot, c_int), int(super_total, c_int))
  call system_clock(t_now)
  dt_val = dble(t_now - t_start) / dble(clock_rate)
  !$omp atomic
  acc_gpu = acc_gpu + dt_val

  ! Apply compact results to unew
  call system_clock(t_start)

  ! Level L scatter (direct, conflict-free): apply add_unew to unew
  do g = 1, super_total
     ig = gstate%super_ind_grid(g)
     do ind_son = 1, 8
        ic = ICELL_OF(ig,ind_son)
        do ivar = 1, nvar
           unew(ic, ivar) = unew(ic, ivar) + gstate%super_add_unew(g, ind_son, ivar)
        end do
        if (pressure_fix) then
           divu(ic) = divu(ic) + gstate%super_add_divu_l(g, ind_son)
           enew(ic) = enew(ic) + gstate%super_add_enew_l(g, ind_son)
        end if
     end do
  end do

  ! Level L-1 scatter: apply add_lm1 entries to per-thread buffer
  ! face 1=-x, 2=+x, 3=-y, 4=+y, 5=-z, 6=+z (RAMSES convention)
  do g = 1, super_total
     ig = gstate%super_ind_grid(g)
     do face = 1, 2*ndim
        igridn_tmp = morton_nbor_grid(ig, ilevel, face)
        if (igridn_tmp == 0) then
           icell_nbor = morton_nbor_cell(ig, ilevel, face)
           sbuf%count = sbuf%count + 1
           idx = sbuf%count
           if (idx > sbuf%capacity) call scatter_buf_grow(sbuf)
           sbuf%icell(idx) = icell_nbor
           do ivar = 1, nvar
              sbuf%dunew(idx, ivar) = gstate%super_add_lm1(g, face, ivar)
           end do
           if (pressure_fix) then
              sbuf%ddivu(idx) = gstate%super_add_divu_lm1(g, face)
              sbuf%denew(idx) = gstate%super_add_enew_lm1(g, face)
           end if
        end if
     end do
  end do

  call system_clock(t_now)
  dt_val = dble(t_now - t_start) / dble(clock_rate)
  !$omp atomic
  acc_scatter_l = acc_scatter_l + dt_val
  !$omp atomic
  n_gpu_flushes = n_gpu_flushes + 1

  gstate%off = 0
  gstate%super_n_interp = 0

end subroutine hybrid_gpu_gather_flush_scatter
#endif
