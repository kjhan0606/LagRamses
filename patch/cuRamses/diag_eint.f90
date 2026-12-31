subroutine diag_check_eint(label, ilev_check)
  !------------------------------------------------------------------------
  ! Scan leaf cells and report min(eint) for debugging eint<0 crashes.
  !
  ! ilev_check = 0  : scan ALL levels (for coarse-level operations)
  ! ilev_check > 0  : scan only that level (for per-level operations)
  !
  ! For coarse-level (ilev_check=0): always print min eint (with MPI)
  ! For per-level (ilev_check>0): only print if eint < 0 found locally
  !------------------------------------------------------------------------
  use amr_commons
  use hydro_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  character(len=*), intent(in) :: label
  integer, intent(in) :: ilev_check

  integer :: ilevel, igrid, ind, icell, ncache, info
  integer :: lmin, lmax
  real(dp) :: d, u, v, w, etot, eint
  real(dp) :: eint_min_loc, eint_min_glob
  integer :: ilev_worst_loc, ilev_worst_glob
  ! For negative eint reporting
  real(dp) :: d_worst, u_worst, v_worst, w_worst, etot_worst
  integer :: neg_count_loc, neg_count_glob
  character(len=8) :: entry_stop_env
  integer :: entry_stop_status, entry_stop_length

  ! Diagnostic reads uold; only allocated when hydro=.true.
  ! Several callers in amr_step.jaehyun.f90 (e.g. the unconditional
  ! 'cooling' call at line 833) fire even on poisson-only / DM-only runs.
  if(.not. hydro) return

  if(ilev_check == 0) then
     lmin = levelmin
     lmax = nlevelmax
  else
     lmin = ilev_check
     lmax = ilev_check
  endif

  eint_min_loc = 1d30
  ilev_worst_loc = 0
  neg_count_loc = 0
  d_worst = 0d0; u_worst = 0d0; v_worst = 0d0; w_worst = 0d0; etot_worst = 0d0

  do ilevel = lmin, lmax
     ncache = active(ilevel)%ngrid
     do igrid = 1, ncache
        do ind = 1, twotondim
           icell = ICELL_OF(active(ilevel)%igrid(igrid),ind)
           if(son(icell) /= 0) cycle  ! skip non-leaf
           d = uold(icell,1)
           if(d <= 0d0) cycle
           u = uold(icell,2)/d
           v = uold(icell,3)/d
           w = uold(icell,4)/d
           etot = uold(icell,5)
           eint = etot - 0.5d0*d*(u*u + v*v + w*w)
#ifdef SOLVERmhd
           eint=eint-magnetic_energy(uold(icell,:))
           if(nener>0)eint=eint-sum(uold(icell,inener:inener+nener-1))
#endif
           if(eint < 0d0) neg_count_loc = neg_count_loc + 1
           if(eint < eint_min_loc) then
              eint_min_loc = eint
              ilev_worst_loc = ilevel
              d_worst = d
              u_worst = u
              v_worst = v
              w_worst = w
              etot_worst = etot
           endif
        enddo
     enddo
  enddo

  if(ilev_check == 0) then
     ! Coarse-level: full MPI reduction, always print
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(eint_min_loc, eint_min_glob, 1, &
          MPI_DOUBLE_PRECISION, MPI_MIN, MPI_COMM_WORLD, info)
     call MPI_ALLREDUCE(neg_count_loc, neg_count_glob, 1, &
          MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, info)
#else
     eint_min_glob = eint_min_loc
     neg_count_glob = neg_count_loc
#endif
     if(myid == 1) then
        if(eint_min_glob < 0d0) then
           write(*,'(A,A,A,ES11.3,A,I6)') &
                ' *** DIAG ', trim(label), &
                ': eint_min=', eint_min_glob, ' neg_cells=', neg_count_glob
        else
           write(*,'(A,A,A,ES11.3)') &
                ' DIAG ', trim(label), ': eint_min=', eint_min_glob
        endif
     endif
     ! Also print local details on the rank that has the worst cell
     if(eint_min_loc == eint_min_glob .and. eint_min_glob < 0d0) then
        write(*,'(A,I4,A,I2,A,ES11.3,A,ES11.3,A,3(ES10.2))') &
             ' *** DIAG rank=', myid, ' lev=', ilev_worst_loc, &
             ' eint=', eint_min_loc, ' d=', d_worst, &
             ' v=', u_worst, v_worst, w_worst
     endif
  else
     ! Per-level: only print if negative eint found (no MPI to save cost)
     if(neg_count_loc > 0) then
        write(*,'(A,I4,A,A,A,I2,A,ES11.3,A,I6,A,ES11.3,A,3(ES10.2))') &
             ' *** DIAG rank=', myid, ' ', trim(label), &
             ' lev=', ilev_check, &
             ' eint_min=', eint_min_loc, ' neg=', neg_count_loc, &
             ' d=', d_worst, ' v=', u_worst, v_worst, w_worst
     endif
  endif

  ! Bounded boundary-test mode.  Value 1 is opt-in producer isolation and
  ! acts at the focused level-entry label, after emitting the diagnostic and
  ! before M5.  Value 2 is consumed by the M5 driver after a successful
  ! level-8 transaction. Neither mode is a physical floor or a change to the
  ! material receiver's rejection semantics.
  if(trim(label)=='level-entry')then
     entry_stop_env=''
     call get_environment_variable('SNRT_HYDRO_ENTRY_STOP',entry_stop_env, &
          length=entry_stop_length,status=entry_stop_status)
     if(entry_stop_status==0 .and. entry_stop_length==1 .and. &
          entry_stop_env(1:1)=='1')then
        call clean_stop
     endif
  endif

end subroutine diag_check_eint

subroutine diag_check_nan(label)
  use amr_commons
  use hydro_commons
  use poisson_commons, only: f,rho,phi,scalar_gr
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  character(len=*), intent(in) :: label

  integer :: ilevel, igrid, ind, icell, ncache, info, ivar
  integer :: nan_uold_loc, nan_f_loc
  integer :: nan_uold_glob, nan_f_glob
  integer :: dzero_loc, dzero_glob
  integer :: first_lev, first_ivar
  integer,dimension(4) :: dmo_bad_loc,dmo_bad_glob
  real(dp) :: first_d
  logical,save :: dmo_diag_initialized=.false.
  logical,save :: dmo_diag_enabled=.false.
  character(len=32) :: dmo_diag_env
  integer :: dmo_diag_status,dmo_diag_length

  ! [RESIZABLE] DMO/CUDA gates have no uold allocation.  Still emit a
  ! fail-closed finite-value census over every live gravity/scalar cell so a
  ! missing hydro diagnostic cannot turn into a false PASS.
  if(.not.hydro)then
     if(.not.poisson)return
     ! Keep the additional full-cell scans out of ordinary DMO production.
     ! The CUDA/nGR gate opts in explicitly and records this environment bit.
     if(.not.dmo_diag_initialized)then
        dmo_diag_env=''
        call get_environment_variable('RAMSES_DMO_FINITE_DIAG',dmo_diag_env, &
             length=dmo_diag_length,status=dmo_diag_status)
        dmo_diag_enabled=dmo_diag_status==0 .and. dmo_diag_length==1 .and. &
             dmo_diag_env(1:1)=='1'
        dmo_diag_initialized=.true.
     endif
     if(.not.dmo_diag_enabled)return
     dmo_bad_loc=0
     do ilevel=levelmin,nlevelmax
        ncache=active(ilevel)%ngrid
        do igrid=1,ncache
           do ind=1,twotondim
              icell=ICELL_OF(active(ilevel)%igrid(igrid),ind)
              if(allocated(rho))then
                 if(.not.ieee_is_finite(rho(icell)))dmo_bad_loc(1)=dmo_bad_loc(1)+1
              endif
              if(allocated(phi))then
                 if(.not.ieee_is_finite(phi(icell)))dmo_bad_loc(2)=dmo_bad_loc(2)+1
              endif
              if(allocated(f))then
                 do ivar=1,ndim
                    if(.not.ieee_is_finite(f(icell,ivar))) &
                         dmo_bad_loc(3)=dmo_bad_loc(3)+1
                 enddo
              endif
              if(allocated(scalar_gr))then
                 if(.not.ieee_is_finite(scalar_gr(icell))) &
                      dmo_bad_loc(4)=dmo_bad_loc(4)+1
              endif
           enddo
        enddo
     enddo
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(dmo_bad_loc,dmo_bad_glob,4,MPI_INTEGER,MPI_SUM, &
          MPI_COMM_WORLD,info)
#else
     dmo_bad_glob=dmo_bad_loc
#endif
     if(myid==1)write(*,'(A,A,A,I0,A,I0,A,I0,A,I0)') &
          ' NaN_CHK_DMO ',trim(label),': rho=',dmo_bad_glob(1), &
          ' phi=',dmo_bad_glob(2),' f=',dmo_bad_glob(3), &
          ' scalar=',dmo_bad_glob(4)
     return
  endif

  nan_uold_loc = 0
  nan_f_loc = 0
  dzero_loc = 0
  first_lev = 0
  first_ivar = 0
  first_d = 0d0

  do ilevel = levelmin, nlevelmax
     ncache = active(ilevel)%ngrid
     do igrid = 1, ncache
        do ind = 1, twotondim
           icell = ICELL_OF(active(ilevel)%igrid(igrid),ind)
           if(uold(icell,1) <= 0d0) dzero_loc = dzero_loc + 1
           do ivar = 1, nvar
              if(uold(icell,ivar) /= uold(icell,ivar)) then
                 nan_uold_loc = nan_uold_loc + 1
                 if(first_lev == 0) then
                    first_lev = ilevel
                    first_ivar = ivar
                    first_d = uold(icell,1)
                 end if
              end if
           end do
           if(poisson .and. allocated(f)) then
              do ivar = 1, ndim
                 if(f(icell,ivar) /= f(icell,ivar)) then
                    nan_f_loc = nan_f_loc + 1
                 end if
              end do
           end if
        end do
     end do
  end do

#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(nan_uold_loc, nan_uold_glob, 1, &
       MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, info)
  call MPI_ALLREDUCE(nan_f_loc, nan_f_glob, 1, &
       MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, info)
  call MPI_ALLREDUCE(dzero_loc, dzero_glob, 1, &
       MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, info)
#else
  nan_uold_glob = nan_uold_loc
  nan_f_glob = nan_f_loc
  dzero_glob = dzero_loc
#endif
  if(myid == 1) then
     write(*,'(A,A,A,I10,A,I10,A,I10)') &
          ' NaN_CHK ', trim(label), &
          ': uold=', nan_uold_glob, ' f=', nan_f_glob, &
          ' d0=', dzero_glob
  end if
  if(nan_uold_loc > 0) then
     write(*,'(A,I4,A,A,A,I10,A,I2,A,I2,A,ES11.3)') &
          ' NaN_CHK rank=', myid, ' ', trim(label), &
          ' uold_nan=', nan_uold_loc, &
          ' first_lev=', first_lev, ' first_ivar=', first_ivar, &
          ' d=', first_d
  end if
  if(dzero_loc > 0 .and. nan_uold_loc == 0) then
     write(*,'(A,I4,A,A,A,I10)') &
          ' NaN_CHK rank=', myid, ' ', trim(label), &
          ' d<=0_cells=', dzero_loc
  end if
end subroutine diag_check_nan

! Coarse-stage physical inventory. Cloud masses are diagnostic only: the
! replicated sink catalogue supplies BH mass once globally, never per cloud.
subroutine diag_rar_global_inventory(label)
  use amr_commons, only: dp
  use hydro_commons, only: nvar
  implicit none
  character(len=*),intent(in)::label
  real(dp)::total(nvar+12)
  call diag_rar_inventory_core(label,0,total,.false.)
end subroutine diag_rar_global_inventory

subroutine diag_rar_cooling_inventory(label,ilevel)
  use amr_commons, only: dp
  use hydro_commons, only: nvar
  implicit none
  character(len=*),intent(in)::label
  integer,intent(in)::ilevel
  real(dp)::total(nvar+12)
  call diag_rar_inventory_core(label,ilevel,total,.false.)
end subroutine diag_rar_cooling_inventory

subroutine diag_rar_cool_all_levels()
  use amr_commons, only: dp,levelmin,nlevelmax
  use hydro_commons, only: nvar
  implicit none
  integer::level
  real(dp)::total(nvar+12)

  ! Only loop control lies between an after-record and the next before-record.
  ! Keep the whole-box inventory at each state where cooling has acted.
  do level=nlevelmax,levelmin,-1
     call diag_rar_inventory_core('before_cooling',level,total,level<nlevelmax)
     call cooling_fine(level)
     call diag_rar_inventory_core('after_cooling',level,total,.false.)
  enddo
end subroutine diag_rar_cool_all_levels

subroutine diag_rar_inventory_core(label,call_level,total,reuse_inventory)
  use amr_commons
  use hydro_commons
  use pm_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  character(len=*),intent(in)::label
  integer,intent(in)::call_level
  real(dp),intent(inout)::total(nvar+12)
  logical,intent(in)::reuse_inventory
  character(len=8)::enabled
  integer::status,lev,g,grid,child,cell,info,cpu
  logical::merged,seed_lists
  real(dp)::local(nvar+12),volume
  logical,allocatable::seen(:)
#ifdef RAR_POPIII_Q_MPI
  integer,parameter::audit_kind=selected_real_kind(30)
  real(audit_kind)::wide(nvar)
  logical::audit_return
  integer::audit_from
#endif
  enabled=''
  call get_environment_variable('RAR_GLOBAL_INVENTORY',enabled,status=status)
  if(status/=0.or.trim(enabled)/='1')return
  if(.not.hydro)return
  if(reuse_inventory)then
     if(myid==1)call write_inventory()
     return
  endif
#ifdef RAR_POPIII_Q_MPI
  ! Independent sum over the same owned leaves. Do not downcast or
  ! allreduce the rank totals before taking the before/after difference.
  audit_return=.false.
  if(label=='before_native_return'.or.label=='after_native_return')then
     call get_environment_variable('RAR_RETURN_AUDIT_FROM',enabled,status=status)
     if(status==0.and.len_trim(enabled)>0)then
        read(enabled,*,iostat=status)audit_from
        if(status==0)audit_return=nstep_coarse>=audit_from
     endif
  endif
  wide=0
#endif
  ! A merge leaves stale child heads. QUMOND merges immediately before
  ! seeding and partitions again after this pair of inventory calls.
  seed_lists=.false.
#ifdef RAR_POPIII_Q_MPI
  seed_lists=pic.and.call_level==0.and.(label=='before_native_seed'.or.label=='after_native_seed')
#endif
  merged=.false.
  if(pic.and.nstep_coarse>0.and.call_level==0.and. &
       (label=='before_agn'.or.label=='after_agn'))then
     call get_environment_variable('RAR_MERGED_AGN_INVENTORY',enabled,status=status)
     merged=status==0.and.trim(enabled)=='1'
  endif
  merged=merged.or.seed_lists
  local=0d0
  if(pic)then
     allocate(seen(size(idp)));seen=.false.
  endif
  do lev=levelmin,nlevelmax
     volume=(boxlen/dble(icoarse_max-icoarse_min+1)*0.5d0**lev)**ndim
     do g=1,active(lev)%ngrid
        grid=active(lev)%igrid(g)
        do child=1,twotondim
           cell=ICELL_OF(grid,child)
           if(son(cell)/=0)cycle
           local(1:nvar)=local(1:nvar)+uold(cell,1:nvar)*volume
#ifdef RAR_POPIII_Q_MPI
           if(audit_return)wide=wide+real(uold(cell,1:nvar),audit_kind)*real(volume,audit_kind)
#endif
           local(nvar+1)=local(nvar+1)+1d0
        enddo
        if(pic.and..not.merged)call count_list(grid)
     enddo
  enddo
  if(seed_lists)then
     ! Follow the active and received base grids exactly as in
     ! native_sinks_sync_clouds(.true.) and check_base_lists.
     do g=1,active(levelmin)%ngrid
        call count_list(active(levelmin)%igrid(g))
     enddo
     do cpu=1,ncpu
        if(cpu==myid)cycle
        do g=1,reception(cpu,levelmin)%ngrid
           call count_list(reception(cpu,levelmin)%igrid(g))
        enddo
     enddo
     if(count(seen)/=npart)local(nvar+10)=local(nvar+10)+1d0
     if(myid==1)write(*,*) 'RAR_MERGED_QUMOND_SEED_V1 ',trim(label),nstep_coarse
  else if(merged)then
     ! merge_tree_fine leaves stale child heads. make_tree_fine may have
     ! moved a live particle to a reception grid before virtual_tree_fine.
     do cpu=1,ncpu
        grid=headl(cpu,levelmin)
        do g=1,numbl(cpu,levelmin)
           if(grid<1.or.grid>size(numbp))then
              local(nvar+10)=local(nvar+10)+1d0
              exit
           endif
           call count_list(grid)
           grid=next(grid)
        enddo
     enddo
     if(count(seen)+numbp_free/=npartmax)local(nvar+10)=local(nvar+10)+1d0
     if(myid==1)write(*,*) 'RAR_MERGED_AGN_INVENTORY_V1 ',trim(label),nstep_coarse
  endif
  if(allocated(seen))deallocate(seen)
#ifdef RAR_POPIII_Q_MPI
  if(audit_return)write(*,'(A,1X,A,2(1X,I0),*(1X,ES45.35E4))') &
       'RAR_RETURN_WIDE_V1',trim(label),myid,nstep_coarse,wide
#endif
  if(myid==1.and.nsink>0)then
     local(nvar+8)=sum(msink(1:nsink))
     local(nvar+12)=real(nsink,dp)
  endif
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(local,total,nvar+12,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#else
  total=local
#endif
  if(myid==1)call write_inventory()
contains
  subroutine write_inventory()
    if(call_level>0)then
       write(*,*) 'RAR_GLOBAL_INVENTORY_V2',trim(label),nstep_coarse,t,aexp,call_level,nvar,total
    else
       write(*,*) 'RAR_GLOBAL_INVENTORY_V1',trim(label),nstep_coarse,aexp,nvar,total
    endif
  end subroutine write_inventory

  subroutine count_list(igrid)
    integer,intent(in)::igrid
    integer::part,j
    part=headp(igrid)
    do j=1,numbp(igrid)
       if(part<1.or.part>size(idp))then
          local(nvar+10)=local(nvar+10)+1d0
          exit
       endif
       if(seen(part))then
          local(nvar+9)=local(nvar+9)+1d0
       else
          seen(part)=.true.
          select case(ptypep(part))
          case(PTYPE_DM)
             local(nvar+2)=local(nvar+2)+1d0
             local(nvar+3)=local(nvar+3)+mp(part)
          case(PTYPE_STAR)
             local(nvar+4)=local(nvar+4)+1d0
             local(nvar+5)=local(nvar+5)+mp(part)
          case(PTYPE_SINK)
             local(nvar+6)=local(nvar+6)+1d0
             local(nvar+7)=local(nvar+7)+mp(part)
          case default
             local(nvar+11)=local(nvar+11)+mp(part)
          end select
       endif
       part=nextp(part)
    enddo
    if(merged.and.part/=0)local(nvar+10)=local(nvar+10)+1d0
  end subroutine count_list
end subroutine diag_rar_inventory_core
