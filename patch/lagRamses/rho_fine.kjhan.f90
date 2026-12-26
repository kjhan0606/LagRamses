!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine rho_fine(ilevel,icount)
  use amr_commons
  use amr_parameters, only: MAXLEVEL
  use pm_commons
  use hydro_commons
  use poisson_commons
  use cooling_module
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel,icount
  !------------------------------------------------------------------
  ! This routine computes the density field at level ilevel using
  ! the CIC scheme. Particles that are not entirely in
  ! level ilevel contribute also to the level density field
  ! (boundary particles) using buffer grids.
  ! Array flag1, flag2 and phi are used as temporary work space.
  ! Array rho and cpu_map2 are stored with:
  ! - rho containing the Poisson source term
  ! - cpu_map2 containing the refinement map due to particle
  !   number density criterion (quasi Lagrangian mesh).
  !------------------------------------------------------------------
  integer::icpu,ind,i,info,nx_loc,ibound,idim,icell,mapdiag_status
  integer::lv_fdm,ig_fdm,ip_fdm,icell_fdm,has_ns_loc,has_ns_all
  integer,save,dimension(1:MAXLEVEL)::void_map_report_step=-huge(1)
  integer(kind=8),dimension(1:3)::void_map_count,void_map_count_all
  integer(kind=8)::mapdiag_count,mapdiag_total
  real(dp)::dx,d_scale,scale,dx_loc,scalar,dx_fdm_vol,fdm_mass_loc,rho_fdm_val
  real(dp)::d0,m_refine_loc,dx_min,vol_min,mstar,msnk,nISM,nCOM
  real(dp)::mapdiag_phi_min,mapdiag_phi_max
  real(kind=8)::total,total_all,total2,total2_all,tms
  real(kind=8),dimension(2)::totals_in,totals_out
  logical::multigrid=.false.,is_fdm_fluid_lv
  logical,save::pure_composite_fdm=.false.
  logical,save::mapdiag_checked=.false.,mapdiag_enabled=.false.
  character(len=8)::mapdiag_env
  real(kind=8),dimension(1:ndim+1)::multipole_in,multipole_out

  if(.not. poisson)return
  if(numbtot(1,ilevel)==0)return
  if(.not.mapdiag_checked)then
     mapdiag_env=''
     call get_environment_variable('RAR_AMR_MAP_DIAGNOSTICS',mapdiag_env, &
          & status=mapdiag_status)
     mapdiag_enabled=(mapdiag_status==0.and.trim(mapdiag_env)=='1')
     mapdiag_checked=.true.
  end if
  if(verbose)write(*,111)ilevel

  ! Mesh spacing in that level
  dx=0.5D0**ilevel 
  nx_loc=icoarse_max-icoarse_min+1
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale
  if(ilevel==levelmin)then
     multipole=0d0
     pure_composite_fdm=.false.
     if(use_fdm .and. fdm_kinetic==2 .and. .not.fdm_use_hjm .and. fdm_composite_gravity .and. .not.hydro)then
        has_ns_loc=0
        if(pic .and. npart>0)then
           do lv_fdm=levelmin,nlevelmax
              do ig_fdm=1,active(lv_fdm)%ngrid
                 ip_fdm=headp(active(lv_fdm)%igrid(ig_fdm))
                 do while(ip_fdm/=0)
                    if(ptypep(ip_fdm)/=PTYPE_SINK)then
                       has_ns_loc=1
                       exit
                    end if
                    ip_fdm=nextp(ip_fdm)
                 end do
                 if(has_ns_loc/=0)exit
              end do
              if(has_ns_loc/=0)exit
           end do
        end if
        has_ns_all=has_ns_loc
#ifndef WITHOUTMPI
        if(pic)then
           call MPI_ALLREDUCE(has_ns_loc,has_ns_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
        end if
#endif
        pure_composite_fdm=(has_ns_all==0)
     end if
  end if

  ! Compute FPR-adjusted effective m_refine for this level
  call compute_fpr_m_refine_eff(ilevel)

  !-------------------------------------------------------
  ! Initialize rho to analytical and baryon density field
  !-------------------------------------------------------
  if(ilevel==levelmin.or.icount>1)then
     do i=nlevelmax,ilevel,-1
        ! Compute mass multipole
        if(hydro)call multipole_fine(i)
        ! Perform TSC using pseudo-particle
#ifdef TSC
        if (ndim==3)then
           call tsc_from_multipole(i)
        else
           write(*,*)'TSC not supported for ndim neq 3'
           call clean_stop
        end if
#else
        ! Perform CIC using pseudo-particle
        call cic_from_multipole(i)
#endif
        ! Update boundaries
        call make_virtual_reverse_dp(rho(1),i)
        call make_virtual_fine_dp   (rho(1),i)
     end do
  end if

  !--------------------------
  ! Initialize fields to zero
  !--------------------------
!$omp parallel do private(ind,i,idim)
  do ind=1,twotondim
     do i=1,active(ilevel)%ngrid
        phi(ICELL_OF(active(ilevel)%igrid(i),ind))=0.0D0
     end do
     if(pure_composite_fdm .and. allocated(f))then
        do idim=1,ndim
           do i=1,active(ilevel)%ngrid
              f(ICELL_OF(active(ilevel)%igrid(i),ind),idim)=0.0D0
           end do
        end do
     endif
     if(ilevel==cic_levelmax)then
        do i=1,active(ilevel)%ngrid
           rho_top(ICELL_OF(active(ilevel)%igrid(i),ind))=0.0D0
        end do
     endif
  end do
  if(cic_levelmax>0.and.ilevel>cic_levelmax)then
!$omp parallel do private(ind,i)
     do ind=1,twotondim
        do i=1,active(ilevel)%ngrid
           rho_top(ICELL_OF(active(ilevel)%igrid(i),ind))=rho_top(father(active(ilevel)%igrid(i)))
           rho(ICELL_OF(active(ilevel)%igrid(i),ind))=rho(ICELL_OF(active(ilevel)%igrid(i),ind))+ &
                & rho_top(ICELL_OF(active(ilevel)%igrid(i),ind))
        end do
     end do
  endif

  !-------------------------------------------------------------------------
  ! Initialize "number density" field to baryon number density in array phi.
  !-------------------------------------------------------------------------
  if(m_refine_eff(ilevel)>-1.0d0 .and. .not.ic_refmap_fixed)then
     d_scale=max(mass_sph/dx_loc**ndim,smallr)
!$omp parallel do private(ind,i, scalar)
     do ind=1,twotondim
        if(hydro)then
           if(ivar_refine>0)then
              do i=1,active(ilevel)%ngrid
                 scalar=uold(ICELL_OF(active(ilevel)%igrid(i),ind),ivar_refine) &
                      & /max(uold(ICELL_OF(active(ilevel)%igrid(i),ind),1),smallr)
                 if(scalar>var_cut_refine)then
                    phi(ICELL_OF(active(ilevel)%igrid(i),ind))= &
                         & rho(ICELL_OF(active(ilevel)%igrid(i),ind))/d_scale
                 endif
              end do
           else
              do i=1,active(ilevel)%ngrid
                 phi(ICELL_OF(active(ilevel)%igrid(i),ind))= &
                      & rho(ICELL_OF(active(ilevel)%igrid(i),ind))/d_scale
              end do
           endif
        endif
     end do
  endif

  !-------------------------------------------------------
  ! Initialize rho and phi to zero in virtual boundaries
  !-------------------------------------------------------
!$omp parallel do private(icpu,ind,i,idim)
  do icpu=1,ncpu
     do ind=1,twotondim
        do i=1,reception(icpu,ilevel)%ngrid
           rho(ICELL_OF(reception(icpu,ilevel)%igrid(i),ind))=0.0D0
           phi(ICELL_OF(reception(icpu,ilevel)%igrid(i),ind))=0.0D0
        end do
        if(pure_composite_fdm .and. allocated(f))then
           do idim=1,ndim
              do i=1,reception(icpu,ilevel)%ngrid
                 f(ICELL_OF(reception(icpu,ilevel)%igrid(i),ind),idim)=0.0D0
              end do
           end do
        endif
        if(ilevel==cic_levelmax)then
           do i=1,reception(icpu,ilevel)%ngrid
              rho_top(ICELL_OF(reception(icpu,ilevel)%igrid(i),ind))=0.0D0
           end do
        endif
     end do
  end do

  !---------------------------------------------------------
  ! Compute particle contribution to density field
  !---------------------------------------------------------
  ! Compute density due to current level particles
  if(pic .and. .not.(pure_composite_fdm .and. fdm_direct_sink_gravity))then
     call rho_from_current_level(ilevel)
  end if
  ! FDM density contribution: wave levels rho = |psi|^2;
  ! HJM and fdm_kinetic=2 fluid levels store (rho, S) so psi_re IS the density.
  ! In pure-composite mode (no hydro, no non-sink particles), fdm_fine_wave solves
  ! composite 4th-order -L Phi = src directly; skip FDM in RAMSES rho so RAMSES
  ! Poisson carries only sink-sink gravity without double counting.
  if(use_fdm .and. .not.pure_composite_fdm)then
     is_fdm_fluid_lv=(fdm_use_hjm .and. ilevel < fdm_first_wave_level) .or. &
          & (fdm_kinetic==2 .and. .not.fdm_use_hjm .and. ilevel < levelmin + fdm_fluid_levels)
     if(is_fdm_fluid_lv)then
!$omp parallel do collapse(2) private(icell) schedule(static)
        do ind=1,twotondim
           do i=1,active(ilevel)%ngrid
              icell=ICELL_OF(active(ilevel)%igrid(i),ind)
              rho(icell) = rho(icell) + max(psi_re(icell),0.0d0)
           end do
        end do
!$omp end parallel do
     else
!$omp parallel do collapse(2) private(icell) schedule(static)
        do ind=1,twotondim
           do i=1,active(ilevel)%ngrid
              icell=ICELL_OF(active(ilevel)%igrid(i),ind)
              rho(icell) = rho(icell) + psi_re(icell)**2 + psi_im(icell)**2
           end do
        end do
!$omp end parallel do
     end if
  end if
  ! Update boudaries
  call make_virtual_reverse_dp(rho(1),ilevel)
  call make_virtual_fine_dp   (rho(1),ilevel)
  if(ilevel==cic_levelmax)then
     call make_virtual_reverse_dp(rho_top(1),ilevel)
  endif
  if(cic_levelmax>0.and.ilevel>=cic_levelmax)then
     call make_virtual_fine_dp   (rho_top(1),ilevel)
  endif
  if(m_refine_eff(ilevel)>-1.0d0 .and. .not.ic_refmap_fixed)then
     call make_virtual_reverse_dp(phi(1),ilevel)
     call make_virtual_fine_dp   (phi(1),ilevel)
  endif

  ! In the void workflow, the passive scalar is the advected Lagrangian
  ! support of the target. Apply the same support to the ordinary mass map.
  ! This prevents coarse gas outside a multilevel zoom from being measured in
  ! units of the finest-level mass_sph and opening the full box. The V-web
  ! base and wall floors are added independently in flag_utils. This branch
  ! is a strict no-op for ordinary simulations.
  if(m_refine_eff(ilevel)>-1.0d0 .and. .not.ic_refmap_fixed .and. void_web_refine .and. &
       & void_web_scope_ivar>ndim+2)then
!$omp parallel do private(ind,i,scalar)
     do ind=1,twotondim
        do i=1,active(ilevel)%ngrid
           scalar=uold(ICELL_OF(active(ilevel)%igrid(i),ind),void_web_scope_ivar) &
                & /max(uold(ICELL_OF(active(ilevel)%igrid(i),ind),1),smallr)
           if(scalar<=void_web_scope_cut) &
                & phi(ICELL_OF(active(ilevel)%igrid(i),ind))=0.0d0
        end do
     end do
  end if

  ! FPR Poisson source smoothing (Gnedin 2016)
  if(cosmo .and. dr_proper > 0.0d0 .and. ilevel > levelmin) then
     call fpr_smooth_rho(ilevel)
  end if

  !--------------------------------------------------------------
  ! Compute multipole contribution from all cpus and set rho_tot
  !--------------------------------------------------------------
  if(ilevel==levelmin .and. use_fdm .and. .not.pure_composite_fdm)then
     fdm_mass_loc=0.0d0
     do lv_fdm=levelmin,nlevelmax
        if(active(lv_fdm)%ngrid<=0)cycle
        dx_fdm_vol=((0.5d0**lv_fdm)*scale)**ndim
        is_fdm_fluid_lv=(fdm_use_hjm .and. lv_fdm < fdm_first_wave_level) .or. &
             & (fdm_kinetic==2 .and. .not.fdm_use_hjm .and. lv_fdm < levelmin + fdm_fluid_levels)
        do ind=1,twotondim
           do ig_fdm=1,active(lv_fdm)%ngrid
              icell_fdm=ICELL_OF(active(lv_fdm)%igrid(ig_fdm),ind)
              if(son(icell_fdm)/=0)cycle
              if(is_fdm_fluid_lv)then
                 rho_fdm_val=max(psi_re(icell_fdm),0.0d0)
              else
                 rho_fdm_val=psi_re(icell_fdm)**2+psi_im(icell_fdm)**2
              end if
              fdm_mass_loc=fdm_mass_loc+rho_fdm_val*dx_fdm_vol
           end do
        end do
     end do
     multipole(1)=multipole(1)+fdm_mass_loc
  end if
#ifndef WITHOUTMPI
  if(ilevel==levelmin)then
     multipole_in=multipole
     call MPI_ALLREDUCE(multipole_in,multipole_out,ndim+1,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
     multipole=multipole_out
  endif
#endif
  if(nboundary==0)then
     rho_tot=multipole(1)/scale**ndim
     if(debug)write(*,*)'rho_average=',rho_tot
  else
     rho_tot=0d0
  endif

  !----------------------------------------------------
  ! Reset rho and phi in physical boundaries
  !----------------------------------------------------
  do ibound=1,nboundary
     do ind=1,twotondim
        do i=1,boundary(ibound,ilevel)%ngrid
           phi(ICELL_OF(boundary(ibound,ilevel)%igrid(i),ind))=0.0
           rho(ICELL_OF(boundary(ibound,ilevel)%igrid(i),ind))=0.0
        end do
     end do
  end do

  !-----------------------------------------
  ! Compute quasi Lagrangian refinement map
  !-----------------------------------------
  if(m_refine_eff(ilevel)>-1.0d0 .and. .not.ic_refmap_fixed)then
!$omp parallel do private(ind,i)
     do ind=1,twotondim
        do i=1,active(ilevel)%ngrid
           if(phi(ICELL_OF(active(ilevel)%igrid(i),ind))>=m_refine_eff(ilevel))then
              cpu_map2(ICELL_OF(active(ilevel)%igrid(i),ind))=1
           else
              cpu_map2(ICELL_OF(active(ilevel)%igrid(i),ind))=0
           end if
        end do
     end do
     ! Update boundaries
     call make_virtual_fine_int(cpu_map2(1),ilevel)

     ! Opt-in diagnostic of the density-derived refinement mask. This is
     ! emitted before flag/refine consumes cpu_map2, so a zoom-wide mask leak
     ! can be distinguished from capacity growth alone.
     if(mapdiag_enabled.and.myid==1)then
        mapdiag_count=0_8
        mapdiag_total=0_8
        mapdiag_phi_min=huge(1.0d0)
        mapdiag_phi_max=-huge(1.0d0)
        do ind=1,twotondim
           do i=1,active(ilevel)%ngrid
              icell=ICELL_OF(active(ilevel)%igrid(i),ind)
              mapdiag_total=mapdiag_total+1_8
              if(cpu_map2(icell)==1)mapdiag_count=mapdiag_count+1_8
              mapdiag_phi_min=min(mapdiag_phi_min,phi(icell))
              mapdiag_phi_max=max(mapdiag_phi_max,phi(icell))
           end do
        end do
        if(mapdiag_total==0_8)then
           mapdiag_phi_min=0.0d0
           mapdiag_phi_max=0.0d0
        end if
        write(*,'(A,I0,A,I0,A,I0,A,I0,A,ES12.4,A,ES12.4,A,ES12.4,A,L1)') &
             '[RAR_AMR_MAP] source=density level=',ilevel, &
             ' step=',nstep_coarse,' active=',mapdiag_total, &
             ' flagged=',mapdiag_count,' m_refine=',m_refine_eff(ilevel), &
             ' phi_min=',mapdiag_phi_min,' phi_max=',mapdiag_phi_max, &
             ' init=',init
     end if

     ! Report the localized mass map once per level and coarse step. Besides
     ! documenting production runs, this makes a full-box refinement leak
     ! visible before the next level is allocated.
     if(void_web_refine .and. void_web_scope_ivar>ndim+2 .and. &
          & void_map_report_step(ilevel)/=nstep_coarse)then
        void_map_count=0_8
!$omp parallel do private(ind,i,scalar) reduction(+:void_map_count)
        do ind=1,twotondim
           do i=1,active(ilevel)%ngrid
              void_map_count(1)=void_map_count(1)+1_8
              scalar=uold(ICELL_OF(active(ilevel)%igrid(i),ind),void_web_scope_ivar) &
                   & /max(uold(ICELL_OF(active(ilevel)%igrid(i),ind),1),smallr)
              if(scalar>void_web_scope_cut) &
                   & void_map_count(2)=void_map_count(2)+1_8
              if(cpu_map2(ICELL_OF(active(ilevel)%igrid(i),ind))==1) &
                   & void_map_count(3)=void_map_count(3)+1_8
           end do
        end do
#ifndef WITHOUTMPI
        call MPI_ALLREDUCE(void_map_count,void_map_count_all,3,MPI_INTEGER8, &
             & MPI_SUM,MPI_COMM_WORLD,info)
#else
        void_map_count_all=void_map_count
#endif
        if(myid==1)write(*,'(A,I3,A,I8,A,3I14,A,F9.6)') &
             & ' Void scoped mass map: level=',ilevel,' step=',nstep_coarse, &
             & ' active/scope/flag=',void_map_count_all, &
             & ' flag_fraction=',dble(void_map_count_all(3))/ &
             & dble(max(void_map_count_all(1),1_8))
        void_map_report_step(ilevel)=nstep_coarse
     end if
  end if

  ! In fixed-IC-map mode the parent cells with an existing child grid are
  ! the live spatial support. Report that support before the next refine pass.
  if(ic_refmap_fixed.and.ivar_refine==0.and.mapdiag_enabled.and.myid==1)then
     mapdiag_count=0_8
     mapdiag_total=0_8
     do ind=1,twotondim
        do i=1,active(ilevel)%ngrid
           icell=ICELL_OF(active(ilevel)%igrid(i),ind)
           mapdiag_total=mapdiag_total+1_8
           if(son(icell)>0)mapdiag_count=mapdiag_count+1_8
        end do
     end do
     write(*,'(A,I0,A,I0,A,I0,A,I0)') &
          '[RAR_AMR_MAP] source=ic_refmap_preserved level=',ilevel, &
          ' step=',nstep_coarse,' active=',mapdiag_total, &
          ' flagged=',mapdiag_count
  end if

  ! Opt-in diagnostic used by the small nDGP AMR source characterization.
  ! It observes the completed Poisson density map without changing it.
  call dump_ndgp_source_diag(ilevel,icount)

!!$  do ind=1,twotondim
!!$     iskip=ncoarse+(ind-1)*ngridmax
!!$     do i=1,active(ilevel)%ngrid
!!$        print*,rho(active(ilevel)%igrid(i)+iskip),rho_tot
!!$     end do
!!$  end do
  

#ifdef _OPENMP
111 format('  +Entering rho_fine for level ',I2)
#else
111 format('   Entering rho_fine for level ',I2)
#endif
  
end subroutine rho_fine
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine dump_ndgp_source_diag(ilevel,icount)
  use amr_commons
  use amr_parameters, only: MAXLEVEL
  use poisson_commons
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel,icount
  logical,save,dimension(1:MAXLEVEL)::dumped=.false.
  character(len=32)::env
  character(len=128)::filename
  integer::env_status,unit,ios,i,ind,igrid,icell,refined
  integer::ix,iy,iz
  integer(kind=8)::twotol
  integer(kind=8),dimension(1:3)::grid_key,cell_key,period

  if(dumped(ilevel))return
  if(nstep/=0 .or. icount/=1)return
  env=''
  call get_environment_variable('RAMSES_NDGP_SOURCE_DIAG',env,status=env_status)
  if(env_status/=0 .or. trim(env)/='1')return
  if(ndim/=3)then
     if(myid==1)write(*,*)'NDGP source diagnostic requires ndim=3'
     call clean_stop
  endif

  twotol=ishft(1_8,ilevel)
  period=(/int(nx,8),int(ny,8),int(nz,8)/)*twotol
  write(filename,'("ndgp_source_l",I3.3,"_rank",I5.5,".tsv")') ilevel,myid
  open(newunit=unit,file=trim(filename),status='new',action='write', &
       & form='formatted',iostat=ios)
  if(ios/=0)then
     write(*,*)'Cannot create nDGP source diagnostic file ',trim(filename), &
          & ' rank=',myid,' iostat=',ios
     call clean_stop
  endif
  write(unit,'(A,I0,A,I0,A,I0,A,I0,A,ES26.17E3)') &
       & '# schema=ndgp-source-v1 rank=',myid,' level=',ilevel, &
       & ' nstep=',nstep,' icount=',icount,' rho_tot=',rho_tot
  write(unit,'(A)') '# level x y z rho rho_tot refined'
  do i=1,active(ilevel)%ngrid
     igrid=active(ilevel)%igrid(i)
     grid_key(1)=nint(xg(igrid,1)*dble(twotol),kind=8)
     grid_key(2)=nint(xg(igrid,2)*dble(twotol),kind=8)
     grid_key(3)=nint(xg(igrid,3)*dble(twotol),kind=8)
     do ind=1,twotondim
        ix=mod(ind-1,2)
        iy=mod((ind-1)/2,2)
        iz=mod((ind-1)/4,2)
        cell_key(1)=modulo(grid_key(1)+int(ix,8)-1_8,period(1))
        cell_key(2)=modulo(grid_key(2)+int(iy,8)-1_8,period(2))
        cell_key(3)=modulo(grid_key(3)+int(iz,8)-1_8,period(3))
        icell=ICELL_OF(igrid,ind)
        refined=merge(1,0,son(icell)>0)
        write(unit,'(I0,3(1X,I0),2(1X,ES26.17E3),1X,I0)') &
             & ilevel,cell_key,rho(icell),rho_tot,refined
     end do
  end do
  close(unit,iostat=ios)
  if(ios/=0)then
     write(*,*)'Cannot close nDGP source diagnostic file ',trim(filename), &
          & ' rank=',myid,' iostat=',ios
     call clean_stop
  endif
  dumped(ilevel)=.true.
  write(*,'(A,I0,A,I0,A,I0)') &
       & ' [NDGP_SOURCE_DIAG] rank=',myid,' level=',ilevel, &
       & ' owned_cells=',active(ilevel)%ngrid*twotondim
end subroutine dump_ndgp_source_diag
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################
!##############################################
!##############################################
!##############################################
subroutine rho_from_current_level(ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
#ifdef HYDRO_CUDA
  use pm_gpu_commons
  use pm_gpu_dispatch
  use particle_cuda_interface
  use cuda_commons
  use iso_c_binding
#endif
  implicit none
  integer::ilevel
  !------------------------------------------------------------------
  ! This routine computes the density field at level ilevel using
  ! the CIC scheme from particles that are not entirely in
  ! level ilevel (boundary particles).
  ! Arrays flag1 and flag2 are used as temporary work space.
  !------------------------------------------------------------------
  integer::igrid,jgrid,ipart,jpart,icpu
  integer::i,ig,ip,subnump
#if defined(_OPENMP) && !defined(TSC)
  integer::mythread,nthreads
#ifdef CIC_ATOMIC_SCATTER
  integer,allocatable::nparticles(:),ptrhead(:)
#else
  integer::color_ngtot,gcolor,color,idx,thread_first,thread_last
  integer::first_grid,last_grid,nlocal,ix,iy,iz
  integer,parameter::cic_ncolor_axis=4,cic_ncolor=64
  integer,parameter::cic_color_min_grids=16384
  integer,allocatable::grid_ids(:),grid_color(:),colored_grids(:),cpu_start(:)
  integer,allocatable::color_count(:),color_start(:)
  integer,allocatable::thread_color_count(:,:),thread_color_next(:,:)
  real(dp),allocatable::multipole_thread(:,:)
  real(dp)::color_dx
#endif
#endif
#ifdef HYDRO_CUDA
  integer::npart1,idim,gi,slot,nvec,ngtot,pm_hw,nptot
  logical::rho_gpu
  integer,allocatable::gvec(:)
  integer(c_long_long)::pm_ncell
  integer,dimension(1:nvector)::Lind_grid,Lind_cell,Lind_part,Lind_grid_part
  real(dp),dimension(1:nvector,1:ndim)::Lx0
  real(dp)::dx
#endif
!  integer, dimension(:), allocatable:: nparticles, ptrhead
!  integer mythread, nthreads,nwork,icount,jcount,npart3
!  common /openmpthreads/ mythread, nthreads
!!$omp threadprivate(/openmpthreads/)

#ifdef HYDRO_CUDA
  ! [RESIZABLE] Keep the legacy serial path unchanged unless the particle
  ! deposit mesh is resident and ready on the GPU.  The active GPU path uses
  ! device accumulators while any thread without a stream replays CIC under a
  ! critical section; the two contributions are merged once at the end.
  dx=0.5D0**ilevel
  rho_gpu=.false.
#ifndef TSC
  nptot=0
  do icpu=1,ncpu
     igrid=headl(icpu,ilevel)
     do jgrid=1,numbl(icpu,ilevel)
        if(igrid<=0)exit
        nptot=nptot+numbp(igrid)
        igrid=next(igrid)
     end do
  end do

  if(gpu_particle .and. .not.pm_gpu_dead .and. .not.star .and. .not.sink &
       & .and. (cic_levelmax==0 .or. ilevel<cic_levelmax) &
       & .and. nptot>=pm_gpu_min_part &
       & .and. cuda_pool_is_initialized_c()/=0)then
     pm_ncell=int(ncoarse,c_long_long) &
          & +int(twotondim,c_long_long)*int(ngridmax,c_long_long)
     pm_hw=pm_grid_high_water()
     call cuda_pm_rho_begin_c(son, pm_ncell, int(ncoarse,c_long_long), &
          & int(ngridmax,c_int), int(pm_hw,c_int), &
          & int(amr_block_size,c_int), int(twotondim,c_int))
     rho_gpu=(cuda_pm_rho_is_ready_c()/=0)
     if(rho_gpu)call pm_gpu_alloc()
  end if
#endif

  if(rho_gpu)then
     ngtot=0
     do icpu=1,ncpu
        ngtot=ngtot+numbl(icpu,ilevel)
     end do
     allocate(gvec(1:max(ngtot,1)))
     nvec=0
     do icpu=1,ncpu
        igrid=headl(icpu,ilevel)
        do jgrid=1,numbl(icpu,ilevel)
           if(numbp(igrid)>0)then
              nvec=nvec+1
              gvec(nvec)=igrid
           end if
           igrid=next(igrid)
        end do
     end do

!$omp parallel private(slot,ig,ip,gi,igrid,ipart,jpart,npart1,idim,i, &
!$omp& Lind_grid,Lind_cell,Lind_part,Lind_grid_part,Lx0)
     slot=int(cuda_acquire_stream_c())
     if(slot>=PM_MAX_SLOT)then
        call cuda_release_stream_c(int(slot,c_int))
        slot=-1
     end if
     if(slot>=0)call pm_gpu_reset(slot)
     ig=0
     ip=0
!$omp do schedule(dynamic,8)
     do gi=1,nvec
        igrid=gvec(gi)
        npart1=numbp(igrid)
        ig=ig+1
        Lind_grid(ig)=igrid
        ipart=headp(igrid)
        do jpart=1,npart1
           if(ig==0)then
              ig=1
              Lind_grid(ig)=igrid
           end if
           ip=ip+1
           Lind_part(ip)=ipart
           Lind_grid_part(ip)=ig
           if(ip==nvector)then
              if(slot>=0)then
                 call pm_gpu_append(slot,PM_MODE_RHO,Lind_grid,Lind_part, &
                      & Lind_grid_part,ig,ip,ilevel)
              else
                 do idim=1,ndim
                    do i=1,ig
                       Lx0(i,idim)=xg(Lind_grid(i),idim)-3.0D0*dx
                    end do
                 end do
                 do i=1,ig
                    Lind_cell(i)=father(Lind_grid(i))
                 end do
!$omp critical (cic_deposit)
                 call cic_amr(Lind_cell,Lind_part,Lind_grid_part,Lx0, &
                      & ig,ip,ilevel)
!$omp end critical (cic_deposit)
              end if
              ip=0
              ig=0
           end if
           ipart=nextp(ipart)
        end do
     end do
!$omp end do nowait
     if(ip>0)then
        if(slot>=0)then
           call pm_gpu_append(slot,PM_MODE_RHO,Lind_grid,Lind_part, &
                & Lind_grid_part,ig,ip,ilevel)
        else
           do idim=1,ndim
              do i=1,ig
                 Lx0(i,idim)=xg(Lind_grid(i),idim)-3.0D0*dx
              end do
           end do
           do i=1,ig
              Lind_cell(i)=father(Lind_grid(i))
           end do
!$omp critical (cic_deposit)
           call cic_amr(Lind_cell,Lind_part,Lind_grid_part,Lx0,ig,ip,ilevel)
!$omp end critical (cic_deposit)
        end if
     end if
     if(slot>=0)then
        call pm_gpu_flush(slot,PM_MODE_RHO,ilevel)
        call cuda_release_stream_c(int(slot,c_int))
     end if
!$omp end parallel
     deallocate(gvec)
     call pm_rho_merge()
     return
  end if
#endif

!!$omp parallel
!   mythread = omp_get_thread_num()
!   nthreads = omp_get_num_threads()
!!$omp end parallel
!  allocate(ptrhead(0:nthreads-1), nparticles(0:nthreads-1))


  ! A source grid can deposit only into its 3^NDIM neighboring-grid stencil.
  ! Four-color each coordinate (64 bins in 3-D): grids in one bin are at
  ! least four grid widths apart, including across the periodic power-of-two
  ! mesh.  Their target-cell stencils therefore cannot overlap.  Processing
  ! one bin at a time gives every rho/phi cell a single writer and removes the
  ! atomic scatter bottleneck without rescanning neighboring particles.
#if defined(_OPENMP) && !defined(TSC)
  nthreads=1
!$omp parallel shared(nthreads) private(mythread)
  mythread=omp_get_thread_num()
!$omp single
  nthreads=omp_get_num_threads()
!$omp end single
!$omp end parallel

#ifdef CIC_ATOMIC_SCATTER
  ! Compile-time reference/fallback path used for regression benchmarks.
  allocate(nparticles(0:nthreads-1),ptrhead(0:nthreads-1))
  do icpu=1,ncpu
     if(numbl(icpu,ilevel)>0)then
        call pthreadLinkedList(headl(icpu,ilevel),numbl(icpu,ilevel), &
             & nthreads,nparticles,ptrhead,next)
!$omp parallel private(mythread,subnump,igrid)
        mythread=omp_get_thread_num()
        subnump=nparticles(mythread)
        igrid=ptrhead(mythread)
        if(subnump>0)call sub_rho_from_current_level(ilevel,igrid,subnump)
!$omp end parallel
     endif
  enddo
  deallocate(ptrhead,nparticles)
#else
  ! Avoid bin construction and 64 phase barriers in a one-thread run.  The
  ! linked-list order is already race-free; only the multipole accumulation
  ! moved out of cic_amr and must be supplied explicitly.
  if(nthreads==1)then
     if(ilevel==levelmin)then
        do icpu=1,ncpu
           igrid=headl(icpu,ilevel)
           do jgrid=1,numbl(icpu,ilevel)
              ipart=headp(igrid)
              do jpart=1,numbp(igrid)
                 multipole(1)=multipole(1)+mp(ipart)
                 do i=1,ndim
                    multipole(i+1)=multipole(i+1)+mp(ipart)*xp(ipart,i)
                 enddo
                 ipart=nextp(ipart)
              enddo
              igrid=next(igrid)
           enddo
        enddo
     endif
     do icpu=1,ncpu
        if(numbl(icpu,ilevel)>0)then
           igrid=headl(icpu,ilevel)
           call sub_rho_from_current_level(ilevel,igrid,numbl(icpu,ilevel))
        endif
     enddo
     return
  endif

  color_ngtot=0
  do icpu=1,ncpu
     color_ngtot=color_ngtot+numbl(icpu,ilevel)
  enddo
  ! On sparse coarse levels the fixed 64 barriers cost more than a serial
  ! linked-list pass.  Keep those levels race-free by using one writer.
  if(color_ngtot<cic_color_min_grids)then
     if(ilevel==levelmin)then
        do icpu=1,ncpu
           igrid=headl(icpu,ilevel)
           do jgrid=1,numbl(icpu,ilevel)
              ipart=headp(igrid)
              do jpart=1,numbp(igrid)
                 multipole(1)=multipole(1)+mp(ipart)
                 do i=1,ndim
                    multipole(i+1)=multipole(i+1)+mp(ipart)*xp(ipart,i)
                 enddo
                 ipart=nextp(ipart)
              enddo
              igrid=next(igrid)
           enddo
        enddo
     endif
     do icpu=1,ncpu
        if(numbl(icpu,ilevel)>0)then
           igrid=headl(icpu,ilevel)
           call sub_rho_from_current_level(ilevel,igrid,numbl(icpu,ilevel))
        endif
     enddo
     return
  endif
  if(color_ngtot>0)then
     allocate(grid_ids(1:color_ngtot),grid_color(1:color_ngtot))
     allocate(colored_grids(1:color_ngtot),cpu_start(1:ncpu+1))
     allocate(color_count(0:cic_ncolor-1),color_start(0:cic_ncolor))
     allocate(thread_color_count(0:cic_ncolor-1,0:nthreads-1))
     allocate(thread_color_next(0:cic_ncolor-1,0:nthreads-1))
     color_count=0
     thread_color_count=0
     color_dx=0.5D0**ilevel

     cpu_start(1)=1
     do icpu=1,ncpu
        cpu_start(icpu+1)=cpu_start(icpu)+numbl(icpu,ilevel)
     enddo
!$omp parallel do private(igrid,jgrid) schedule(static)
     do icpu=1,ncpu
        igrid=headl(icpu,ilevel)
        do jgrid=1,numbl(icpu,ilevel)
           grid_ids(cpu_start(icpu)+jgrid-1)=igrid
           igrid=next(igrid)
        enddo
     enddo
!$omp end parallel do

     ! Count colors privately and retain each grid's color for the fill pass.
!$omp parallel private(mythread,thread_first,thread_last,idx,igrid,ix,iy,iz,gcolor)
     mythread=omp_get_thread_num()
     thread_first=1+(color_ngtot*mythread)/nthreads
     thread_last=(color_ngtot*(mythread+1))/nthreads
     do idx=thread_first,thread_last
        igrid=grid_ids(idx)
        ix=int(floor(xg(igrid,1)/(2d0*color_dx)))
        iy=0
        iz=0
#if NDIM >= 2
        iy=int(floor(xg(igrid,2)/(2d0*color_dx)))
#endif
#if NDIM >= 3
        iz=int(floor(xg(igrid,3)/(2d0*color_dx)))
#endif
        gcolor=modulo(ix,cic_ncolor_axis) &
             & +cic_ncolor_axis*modulo(iy,cic_ncolor_axis) &
             & +cic_ncolor_axis*cic_ncolor_axis*modulo(iz,cic_ncolor_axis)
        grid_color(idx)=gcolor
        thread_color_count(gcolor,mythread)= &
             & thread_color_count(gcolor,mythread)+1
     enddo
!$omp end parallel

     color_start(0)=1
     do color=0,cic_ncolor-1
        color_count(color)=sum(thread_color_count(color,0:nthreads-1))
        color_start(color+1)=color_start(color)+color_count(color)
     enddo
     do color=0,cic_ncolor-1
        thread_color_next(color,0)=color_start(color)
        do mythread=1,nthreads-1
           thread_color_next(color,mythread)=thread_color_next(color,mythread-1) &
                & +thread_color_count(color,mythread-1)
        enddo
     enddo
!$omp parallel private(mythread,thread_first,thread_last,idx,gcolor)
     mythread=omp_get_thread_num()
     thread_first=1+(color_ngtot*mythread)/nthreads
     thread_last=(color_ngtot*(mythread+1))/nthreads
     do idx=thread_first,thread_last
        gcolor=grid_color(idx)
        colored_grids(thread_color_next(gcolor,mythread))=grid_ids(idx)
        thread_color_next(gcolor,mythread)=thread_color_next(gcolor,mythread)+1
     enddo
!$omp end parallel

     ! Multipoles are global scalars rather than mesh cells.  Accumulate them
     ! in thread-private slots once, outside the colored deposition phases.
     if(ilevel==levelmin)then
        ! Pad each thread slot to one 64-byte cache line.
        allocate(multipole_thread(1:8,0:nthreads-1))
        multipole_thread=0d0
!$omp parallel private(mythread,idx,igrid,ipart,jpart,i)
        mythread=omp_get_thread_num()
        do idx=mythread+1,color_ngtot,nthreads
           igrid=grid_ids(idx)
           ipart=headp(igrid)
           do jpart=1,numbp(igrid)
              multipole_thread(1,mythread)=multipole_thread(1,mythread)+mp(ipart)
              do i=1,ndim
                 multipole_thread(i+1,mythread)=multipole_thread(i+1,mythread) &
                      & +mp(ipart)*xp(ipart,i)
              enddo
              ipart=nextp(ipart)
           enddo
        enddo
!$omp end parallel
        do mythread=0,nthreads-1
           multipole(1:ndim+1)=multipole(1:ndim+1) &
                & +multipole_thread(1:ndim+1,mythread)
        enddo
        deallocate(multipole_thread)
     endif

!$omp parallel private(mythread,color,nlocal,first_grid,last_grid)
     mythread=omp_get_thread_num()
     do color=0,cic_ncolor-1
        nlocal=color_count(color)
        first_grid=color_start(color)+(nlocal*mythread)/nthreads
        last_grid=color_start(color)+(nlocal*(mythread+1))/nthreads-1
        if(last_grid>=first_grid)then
           call sub_rho_from_grid_vector(ilevel,colored_grids,first_grid, &
                & last_grid-first_grid+1)
        endif
!$omp barrier
     enddo
!$omp end parallel

     deallocate(grid_ids,grid_color,colored_grids,cpu_start)
     deallocate(color_count,color_start,thread_color_count,thread_color_next)
  endif
#endif
#else
  ! Loop over cpus in the serial or TSC implementation.
  do icpu=1,ncpu
     if(numbl(icpu,ilevel) .gt.0) then
         igrid = headl(icpu,ilevel)
         subnump = numbl(icpu,ilevel)
         call  sub_rho_from_current_level(ilevel,igrid,subnump)
     endif
  enddo
#endif
end subroutine rho_from_current_level
!##############################################
!##############################################
!##############################################
!##############################################
subroutine sub_rho_from_current_level(ilevel, igrid, nump)
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
  implicit none
  integer::ilevel
  !------------------------------------------------------------------
  ! This routine computes the density field at level ilevel using
  ! the CIC scheme from particles that are not entirely in
  ! level ilevel (boundary particles).
  ! Arrays flag1 and flag2 are used as temporary work space.
  !------------------------------------------------------------------
  integer::igrid,jgrid,ipart,jpart,idim,icpu
  integer::i,ig,ip,npart1,nump
  real(dp)::dx

  integer,dimension(1:nvector)::ind_grid,ind_cell
  integer,dimension(1:nvector)::ind_part,ind_grid_part
  real(dp),dimension(1:nvector,1:ndim)::x0
    
  ! Mesh spacing in that level
  dx=0.5D0**ilevel 
  
  ! Loop over cpus
! do icpu=1,ncpu
     ! Loop over grids
!    igrid=headl(icpu,ilevel)
     ig=0
     ip=0   
     do jgrid=1,nump
        npart1=numbp(igrid)  ! Number of particles in the grid
        if(npart1>0)then        
           ig=ig+1
           ind_grid(ig)=igrid
           ipart=headp(igrid)
           
           ! Loop over particles
           do jpart=1,npart1
              if(ig==0)then
                 ig=1
                 ind_grid(ig)=igrid
              end if
              ip=ip+1
              ind_part(ip)=ipart
              ind_grid_part(ip)=ig
              if(ip==nvector)then
                 ! Lower left corner of 3x3x3 grid-cube
                 do idim=1,ndim
                    do i=1,ig
                       x0(i,idim)=xg(ind_grid(i),idim)-3.0D0*dx
                    end do
                 end do
                 do i=1,ig
                    ind_cell(i)=father(ind_grid(i))
                 end do
!!$omp critical
#ifdef TSC
                 call tsc_amr(ind_cell,ind_part,ind_grid_part,x0,ig,ip,ilevel)
#else
                 call cic_amr(ind_cell,ind_part,ind_grid_part,x0,ig,ip,ilevel)
#endif
!!$omp end critical
                 ip=0
                 ig=0
              end if
              ipart=nextp(ipart)  ! Go to next particle
           end do
           ! End loop over particles
           
        end if

        igrid=next(igrid)   ! Go to next grid
     end do
     ! End loop over grids

     if(ip>0)then
        ! Lower left corner of 3x3x3 grid-cube
        do idim=1,ndim
           do i=1,ig
              x0(i,idim)=xg(ind_grid(i),idim)-3.0D0*dx
           end do
        end do
        do i=1,ig
           ind_cell(i)=father(ind_grid(i))
        end do
!!$omp critical
#ifdef TSC
        call tsc_amr(ind_cell,ind_part,ind_grid_part,x0,ig,ip,ilevel)
#else
        call cic_amr(ind_cell,ind_part,ind_grid_part,x0,ig,ip,ilevel)
#endif
!!$omp end critical
     end if

! end do
  ! End loop over cpus

end subroutine sub_rho_from_current_level
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine sub_rho_from_grid_vector(ilevel,grid_vector,first_grid,nump)
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
  implicit none
  integer::ilevel,first_grid,nump
  integer,dimension(*)::grid_vector
  integer::igrid,jgrid,ipart,jpart,idim
  integer::i,ig,ip,npart1
  real(dp)::dx
  integer,dimension(1:nvector)::ind_grid,ind_cell
  integer,dimension(1:nvector)::ind_part,ind_grid_part
  real(dp),dimension(1:nvector,1:ndim)::x0

  dx=0.5D0**ilevel
  ig=0
  ip=0
  do jgrid=1,nump
     igrid=grid_vector(first_grid+jgrid-1)
     npart1=numbp(igrid)
     if(npart1>0)then
        ig=ig+1
        ind_grid(ig)=igrid
        ipart=headp(igrid)
        do jpart=1,npart1
           if(ig==0)then
              ig=1
              ind_grid(ig)=igrid
           endif
           ip=ip+1
           ind_part(ip)=ipart
           ind_grid_part(ip)=ig
           if(ip==nvector)then
              do idim=1,ndim
                 do i=1,ig
                    x0(i,idim)=xg(ind_grid(i),idim)-3.0D0*dx
                 enddo
              enddo
              do i=1,ig
                 ind_cell(i)=father(ind_grid(i))
              enddo
              call cic_amr(ind_cell,ind_part,ind_grid_part,x0,ig,ip,ilevel)
              ip=0
              ig=0
           endif
           ipart=nextp(ipart)
        enddo
     endif
  enddo

  if(ip>0)then
     do idim=1,ndim
        do i=1,ig
           x0(i,idim)=xg(ind_grid(i),idim)-3.0D0*dx
        enddo
     enddo
     do i=1,ig
        ind_cell(i)=father(ind_grid(i))
     enddo
     call cic_amr(ind_cell,ind_part,ind_grid_part,x0,ig,ip,ilevel)
  endif
end subroutine sub_rho_from_grid_vector
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine cic_amr(ind_cell,ind_part,ind_grid_part,x0,ng,np,ilevel)
  use amr_commons
  use pm_commons
  use poisson_commons
  use hydro_commons, ONLY: mass_sph
  implicit none
  integer::ng,np,ilevel
  integer ,dimension(1:nvector)::ind_cell,ind_grid_part,ind_part
  real(dp),dimension(1:nvector,1:ndim)::x0
  !------------------------------------------------------------------
  ! This routine computes the density field at level ilevel using
  ! the CIC scheme. Only cells that are in level ilevel
  ! are updated by the input particle list.
  !------------------------------------------------------------------
  logical::error
  integer::j,ind,idim,nx_loc
  real(dp)::dx,dx_loc,scale,vol_loc
#ifndef _OPENMP
  ! Grid-based arrays
  integer ,dimension(1:nvector,1:threetondim),save::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim),save::nbors_father_grids
  ! Particle-based arrays
  logical ,dimension(1:nvector),save::ok
  real(dp),dimension(1:nvector),save::mmm
  real(dp),dimension(1:nvector),save::ttt=0d0
  integer(i8b) ,dimension(1:nvector),save::iii=0
  integer(kind=1),dimension(1:nvector),save::pt_arr=PTYPE_DM
  real(dp),dimension(1:nvector),save::vol2
  real(dp),dimension(1:nvector,1:ndim),save::x,dd,dg
  integer ,dimension(1:nvector,1:ndim),save::ig,id,igg,igd,icg,icd
  real(dp),dimension(1:nvector,1:twotondim),save::vol
  integer ,dimension(1:nvector,1:twotondim),save::igrid,icell,indp,kg
#else
  ! Grid-based arrays
  integer ,dimension(1:nvector,1:threetondim)::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim)::nbors_father_grids
  ! Particle-based arrays
  logical ,dimension(1:nvector)::ok
  real(dp),dimension(1:nvector)::mmm
  real(dp),dimension(1:nvector)::ttt
  integer(i8b) ,dimension(1:nvector)::iii
  integer(kind=1),dimension(1:nvector)::pt_arr
  real(dp),dimension(1:nvector)::vol2
  real(dp),dimension(1:nvector,1:ndim)::x,dd,dg
  integer ,dimension(1:nvector,1:ndim)::ig,id,igg,igd,icg,icd
  real(dp),dimension(1:nvector,1:twotondim)::vol
  integer ,dimension(1:nvector,1:twotondim)::igrid,icell,indp,kg
#endif
  real(dp),dimension(1:3)::skip_loc



  ! Mesh spacing in that level
  dx=0.5D0**ilevel 
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale
  vol_loc=dx_loc**ndim


  ! Gather neighboring father cells (should be present anytime !)
  call get3cubefather(ind_cell,nbors_father_cells,nbors_father_grids,ng,ilevel)

  ! Rescale particle position at level ilevel
  do idim=1,ndim
     do j=1,np
        x(j,idim)=xp(ind_part(j),idim)/scale+skip_loc(idim)
     end do
  end do
  do idim=1,ndim
     do j=1,np
        x(j,idim)=x(j,idim)-x0(ind_grid_part(j),idim)
     end do
  end do
  do idim=1,ndim
     do j=1,np
        x(j,idim)=x(j,idim)/dx
     end do
  end do

  ! Gather particle mass
  do j=1,np
     mmm(j)=mp(ind_part(j))
  end do

#if !defined(_OPENMP) || defined(CIC_ATOMIC_SCATTER)
  if(ilevel==levelmin)then
     do j=1,np
#ifdef CIC_ATOMIC_SCATTER
!$omp atomic update
#endif
        multipole(1)=multipole(1)+mp(ind_part(j))
     end do
     do idim=1,ndim
        do j=1,np
#ifdef CIC_ATOMIC_SCATTER
!$omp atomic update
#endif
           multipole(idim+1)=multipole(idim+1)+mp(ind_part(j))*xp(ind_part(j),idim)
        end do
     end do
  end if
#endif


  ! Only entries 1:np are consumed below.  Filling all nvector entries on
  ! every colored batch wastes memory bandwidth, particularly when a color
  ! leaves a thread with a short tail batch.  Each optional field is fully
  ! defined over 1:np before its corresponding physics branch can use it.
  ! Gather particle birth epoch
  if(star)then
     do j=1,np
        ttt(j)=tp(ind_part(j))
     end do
  endif
  ! Gather particle identities
  if(sink)then
     do j=1,np
    iii(j)=idp(ind_part(j))
     end do
  endif
  ! Gather particle type
  do j=1,np
     pt_arr(j)=ptypep(ind_part(j))
  end do

  ! Check for illegal moves
  error=.false.
  do idim=1,ndim
     do j=1,np
        if(x(j,idim)<0.5D0.or.x(j,idim)>5.5D0)error=.true.
     end do
  end do
  if(error)then
     write(*,*)'problem in cic'
     do idim=1,ndim
        do j=1,np
           if(x(j,idim)<0.5D0.or.x(j,idim)>5.5D0)then
              write(*,*)x(j,1:ndim)
           endif
        end do
     end do
     stop
  end if

  ! CIC at level ilevel (dd: right cloud boundary; dg: left cloud boundary)
  do idim=1,ndim
     do j=1,np
        dd(j,idim)=x(j,idim)+0.5D0
        id(j,idim)=dd(j,idim)
        dd(j,idim)=dd(j,idim)-id(j,idim)
        dg(j,idim)=1.0D0-dd(j,idim)
        ig(j,idim)=id(j,idim)-1
     end do
  end do

  ! Compute cloud volumes
#if NDIM==1
  do j=1,np
     vol(j,1)=dg(j,1)
     vol(j,2)=dd(j,1)
  end do
#endif
#if NDIM==2
  do j=1,np
     vol(j,1)=dg(j,1)*dg(j,2)
     vol(j,2)=dd(j,1)*dg(j,2)
     vol(j,3)=dg(j,1)*dd(j,2)
     vol(j,4)=dd(j,1)*dd(j,2)
  end do
#endif
#if NDIM==3
  do j=1,np
     vol(j,1)=dg(j,1)*dg(j,2)*dg(j,3)
     vol(j,2)=dd(j,1)*dg(j,2)*dg(j,3)
     vol(j,3)=dg(j,1)*dd(j,2)*dg(j,3)
     vol(j,4)=dd(j,1)*dd(j,2)*dg(j,3)
     vol(j,5)=dg(j,1)*dg(j,2)*dd(j,3)
     vol(j,6)=dd(j,1)*dg(j,2)*dd(j,3)
     vol(j,7)=dg(j,1)*dd(j,2)*dd(j,3)
     vol(j,8)=dd(j,1)*dd(j,2)*dd(j,3)
  end do
#endif
        
  ! Compute parent grids
  do idim=1,ndim
     do j=1,np
        igg(j,idim)=ig(j,idim)/2
        igd(j,idim)=id(j,idim)/2
     end do
  end do
#if NDIM==1
  do j=1,np
     kg(j,1)=1+igg(j,1)
     kg(j,2)=1+igd(j,1)
  end do
#endif
#if NDIM==2
  do j=1,np
     kg(j,1)=1+igg(j,1)+3*igg(j,2)
     kg(j,2)=1+igd(j,1)+3*igg(j,2)
     kg(j,3)=1+igg(j,1)+3*igd(j,2)
     kg(j,4)=1+igd(j,1)+3*igd(j,2)
  end do
#endif
#if NDIM==3
  do j=1,np
     kg(j,1)=1+igg(j,1)+3*igg(j,2)+9*igg(j,3)
     kg(j,2)=1+igd(j,1)+3*igg(j,2)+9*igg(j,3)
     kg(j,3)=1+igg(j,1)+3*igd(j,2)+9*igg(j,3)
     kg(j,4)=1+igd(j,1)+3*igd(j,2)+9*igg(j,3)
     kg(j,5)=1+igg(j,1)+3*igg(j,2)+9*igd(j,3)
     kg(j,6)=1+igd(j,1)+3*igg(j,2)+9*igd(j,3)
     kg(j,7)=1+igg(j,1)+3*igd(j,2)+9*igd(j,3)
     kg(j,8)=1+igd(j,1)+3*igd(j,2)+9*igd(j,3)
  end do
#endif
  do ind=1,twotondim
     do j=1,np
        igrid(j,ind)=son(nbors_father_cells(ind_grid_part(j),kg(j,ind)))
     end do
  end do

  ! Compute parent cell position
  do idim=1,ndim
     do j=1,np
        icg(j,idim)=ig(j,idim)-2*igg(j,idim)
        icd(j,idim)=id(j,idim)-2*igd(j,idim)
     end do
  end do
#if NDIM==1
  do j=1,np
     icell(j,1)=1+icg(j,1)
     icell(j,2)=1+icd(j,1)
  end do
#endif
#if NDIM==2
  do j=1,np
     icell(j,1)=1+icg(j,1)+2*icg(j,2)
     icell(j,2)=1+icd(j,1)+2*icg(j,2)
     icell(j,3)=1+icg(j,1)+2*icd(j,2)
     icell(j,4)=1+icd(j,1)+2*icd(j,2)
  end do
#endif
#if NDIM==3
  do j=1,np
     icell(j,1)=1+icg(j,1)+2*icg(j,2)+4*icg(j,3)
     icell(j,2)=1+icd(j,1)+2*icg(j,2)+4*icg(j,3)
     icell(j,3)=1+icg(j,1)+2*icd(j,2)+4*icg(j,3)
     icell(j,4)=1+icd(j,1)+2*icd(j,2)+4*icg(j,3)
     icell(j,5)=1+icg(j,1)+2*icg(j,2)+4*icd(j,3)
     icell(j,6)=1+icd(j,1)+2*icg(j,2)+4*icd(j,3)
     icell(j,7)=1+icg(j,1)+2*icd(j,2)+4*icd(j,3)
     icell(j,8)=1+icd(j,1)+2*icd(j,2)+4*icd(j,3)
  end do
#endif

  ! Compute parent cell adress
  do ind=1,twotondim
     do j=1,np
        indp(j,ind)=ICELL_OF(igrid(j,ind),icell(j,ind))
     end do
  end do

  ! Update mass density and number density fields
  do ind=1,twotondim

     do j=1,np
        ok(j)=igrid(j,ind)>0
     end do

     do j=1,np
        vol2(j)=mmm(j)*vol(j,ind)/vol_loc
     end do

     if(cic_levelmax==0.or.ilevel<=cic_levelmax)then
    do j=1,np
       if(ok(j))then
#ifdef CIC_ATOMIC_SCATTER
!$omp atomic update
#endif
          rho(indp(j,ind))=rho(indp(j,ind))+vol2(j)
       end if
    end do
     else if(ilevel>cic_levelmax)then
    if(sink)then
       do j=1,np
          if(ok(j).and. ( pt_arr(j)==PTYPE_STAR .or. pt_arr(j)==PTYPE_SINK ))then
#ifdef CIC_ATOMIC_SCATTER
!$omp atomic update
#endif
         rho(indp(j,ind))=rho(indp(j,ind))+vol2(j)
          endif
       enddo
    else
       do j=1,np
          if(ok(j).and.pt_arr(j)==PTYPE_STAR)then
#ifdef CIC_ATOMIC_SCATTER
!$omp atomic update
#endif
         rho(indp(j,ind))=rho(indp(j,ind))+vol2(j)
          end if
       enddo
    endif
     endif

     if(ilevel==cic_levelmax)then
    if(sink)then
       do j=1,np
          if(ok(j).and.pt_arr(j)/=PTYPE_STAR.and.pt_arr(j)/=PTYPE_SINK)then
#ifdef CIC_ATOMIC_SCATTER
!$omp atomic update
#endif
         rho_top(indp(j,ind))=rho_top(indp(j,ind))+vol2(j)
          end if
       enddo
    else
       do j=1,np
          if(ok(j).and.pt_arr(j)/=PTYPE_STAR)then
#ifdef CIC_ATOMIC_SCATTER
!$omp atomic update
#endif
         rho_top(indp(j,ind))=rho_top(indp(j,ind))+vol2(j)
          end if
       end do
    endif
     endif

     do j=1,np
        vol2(j)=vol(j,ind)
     end do

     ! Remove test particles for static runs
     if(static)then
        do j=1,np
           ok(j)=ok(j).and.mmm(j)>0.0
        end do
     endif

     ! Remove massive dark matter particle
     if(mass_cut_refine>0.0)then
    if(sink)then
       do j=1,np
          if(pt_arr(j)/=PTYPE_STAR.and.pt_arr(j)/=PTYPE_SINK)then
         ok(j)=ok(j).and.mmm(j)<mass_cut_refine
          endif
       end do
    else
       do j=1,np
          if(pt_arr(j)/=PTYPE_STAR)then
         ok(j)=ok(j).and.mmm(j)<mass_cut_refine
          endif
       end do
    endif
     endif

     ! For low mass baryon particles (could be stars or BH clouds)
     if(star)then
    if(sink)then
       do j=1,np
          if(pt_arr(j)==PTYPE_STAR .or. pt_arr(j)==PTYPE_SINK)then
         vol2(j)=vol2(j)*mmm(j)/mass_sph
          endif
       end do
    else
       do j=1,np
          if(pt_arr(j)==PTYPE_STAR)then
         vol2(j)=vol2(j)*mmm(j)/mass_sph
          endif
       end do
    endif
     endif


     if(cic_levelmax==0.or.ilevel<cic_levelmax)then
    do j=1,np
       if(ok(j))then
#ifdef CIC_ATOMIC_SCATTER
!$omp atomic update
#endif
          phi(indp(j,ind))=phi(indp(j,ind))+vol2(j)
       end if
    end do
     else if(ilevel>=cic_levelmax)then
    if(sink)then
       do j=1,np
          if(ok(j).and. ( pt_arr(j)==PTYPE_STAR .or. pt_arr(j)==PTYPE_SINK ))then
#ifdef CIC_ATOMIC_SCATTER
!$omp atomic update
#endif
         phi(indp(j,ind))=phi(indp(j,ind))+vol2(j)
          endif
       enddo
    else
       do j=1,np
          if(ok(j).and.pt_arr(j)==PTYPE_STAR)then
#ifdef CIC_ATOMIC_SCATTER
!$omp atomic update
#endif
         phi(indp(j,ind))=phi(indp(j,ind))+vol2(j)
          end if
       enddo
    endif
     endif

     ! Always refine sinks to the maximum level
     ! by setting particle number density above m_refine_eff(ilevel)
     if(sink_refine)then
        do j=1,np
           if(pt_arr(j)==PTYPE_SINK)then
#ifdef CIC_ATOMIC_SCATTER
!$omp atomic update
#endif
              phi(indp(j,ind))=phi(indp(j,ind))+m_refine_eff(ilevel)
           end if
        end do
     end if
  end do
  
end subroutine cic_amr
!###########################################################
!###########################################################
!###########################################################
!###########################################################
#ifndef _OPENMP
subroutine multipole_fine(ilevel)
  use amr_commons
  use hydro_commons
  use poisson_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel
  !-------------------------------------------------------------------
  ! This routine compute array rho (source term for Poisson equation)
  ! by first reseting array rho to zero, then 
  ! by affecting the gas density to leaf cells, and finally
  ! by performing a restriction operation for split cells.
  ! For pure particle runs, the restriction is not necessary and the
  ! routine only set rho to zero. On the other hand, for the Multigrid
  ! solver, the restriction is necessary in any case.
  !-------------------------------------------------------------------
  integer ::ind,i,icpu,ncache,igrid,ngrid,info,ibound,nx_loc
  integer ::idim,nleaf,nsplit,ix,iy,iz,ind_son,ind_grid_son,ind_cell_son
  integer,dimension(1:nvector),save::ind_grid,ind_cell,ind_leaf,ind_split
  real(dp),dimension(1:nvector,1:ndim),save::xx
  real(dp),dimension(1:nvector),save::dd
  real(kind=8)::vol,dx,dx_loc,scale,vol_loc,mm
  real(dp),dimension(1:3)::skip_loc
  real(dp),dimension(1:twotondim,1:3)::xc

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  ! Mesh spacing in that level
  dx=0.5D0**ilevel 
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale
  vol_loc=dx_loc**ndim
  do ind=1,twotondim
     iz=(ind-1)/4
     iy=(ind-1-4*iz)/2
     ix=(ind-1-2*iy-4*iz)
     if(ndim>0)xc(ind,1)=(dble(ix)-0.5D0)*dx
     if(ndim>1)xc(ind,2)=(dble(iy)-0.5D0)*dx
     if(ndim>2)xc(ind,3)=(dble(iz)-0.5D0)*dx
  end do

  ! Initialize fields to zero
  do ind=1,twotondim
     do i=1,active(ilevel)%ngrid
        unew(ICELL_OF(active(ilevel)%igrid(i),ind),1)=0.0D0
     end do
     do idim=1,ndim
        do i=1,active(ilevel)%ngrid
           unew(ICELL_OF(active(ilevel)%igrid(i),ind),idim+1)=0.0D0
        end do
     end do
  end do

  ! Compute mass multipoles in each cell
  ncache=active(ilevel)%ngrid
  do igrid=1,ncache,nvector
     ngrid=MIN(nvector,ncache-igrid+1)
     do i=1,ngrid
        ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
     end do
     
     ! Loop over cells
     do ind=1,twotondim
        ! Gather cell indices
        do i=1,ngrid
           ind_cell(i)=ICELL_OF(ind_grid(i),ind)
        end do

        ! Gather leaf cells and compute cell centers
        nleaf=0
        do i=1,ngrid
           if(son(ind_cell(i))==0)then
              nleaf=nleaf+1
              ind_leaf(nleaf)=ind_cell(i)
              do idim=1,ndim
                 xx(nleaf,idim)=(xg(ind_grid(i),idim)+xc(ind,idim)-skip_loc(idim))*scale
              end do
           end if
        end do
        
        ! Compute gas multipole for leaf cells only
        if(hydro)then
           do i=1,nleaf
              mm=max(uold(ind_leaf(i),1),smallr)*vol_loc
              unew(ind_leaf(i),1)=unew(ind_leaf(i),1)+mm
           end do
           do idim=1,ndim
              do i=1,nleaf
                 mm=max(uold(ind_leaf(i),1),smallr)*vol_loc
                 unew(ind_leaf(i),idim+1)=unew(ind_leaf(i),idim+1)+mm*xx(i,idim)
              end do
           end do
        endif

        ! Add analytical density profile for leaf cells only
        if(gravity_type < 0)then           
           ! Call user defined routine rho_ana
           call rho_ana(xx,dd,dx_loc,nleaf)
           ! Scatter results to array phi
           do i=1,nleaf
              unew(ind_leaf(i),1)=unew(ind_leaf(i),1)+dd(i)*vol_loc
           end do
           do idim=1,ndim
              do i=1,nleaf
                 mm=dd(i)*vol_loc
                 unew(ind_leaf(i),idim+1)=unew(ind_leaf(i),idim+1)+mm*xx(i,idim)
              end do
           end do           
        end if

        ! Gather split cells
        nsplit=0
        do i=1,ngrid
           if(son(ind_cell(i))>0)then
              nsplit=nsplit+1
              ind_split(nsplit)=ind_cell(i)
           end if
        end do

        ! Add children multipoles
        do ind_son=1,twotondim
           do i=1,nsplit
              ind_grid_son=son(ind_split(i))
              ind_cell_son=ICELL_OF(ind_grid_son,ind_son)
              unew(ind_split(i),1)=unew(ind_split(i),1)+unew(ind_cell_son,1)
           end do
           do idim=1,ndim
              do i=1,nsplit
                 ind_grid_son=son(ind_split(i))
                 ind_cell_son=ICELL_OF(ind_grid_son,ind_son)
                 unew(ind_split(i),idim+1)=unew(ind_split(i),idim+1)+unew(ind_cell_son,idim+1)
              end do
           end do
        end do

     end do
  enddo

  ! Update boundaries
  do idim=1,ndim+1
     call make_virtual_fine_dp(unew(1,idim),ilevel)
  end do

111 format('   Entering multipole_fine for level',i2)

end subroutine multipole_fine
#else
subroutine multipole_fine(ilevel)
  use amr_commons
  use hydro_commons
  use poisson_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel
  !-------------------------------------------------------------------
  ! This routine compute array rho (source term for Poisson equation)
  ! by first reseting array rho to zero, then 
  ! by affecting the gas density to leaf cells, and finally
  ! by performing a restriction operation for split cells.
  ! For pure particle runs, the restriction is not necessary and the
  ! routine only set rho to zero. On the other hand, for the Multigrid
  ! solver, the restriction is necessary in any case.
  !-------------------------------------------------------------------
  integer ::ind,i,icpu,ncache,igrid,ngrid,info,ibound,nx_loc
  integer ::idim,nleaf,nsplit,ix,iy,iz,iskip_son,ind_son,ind_grid_son,ind_cell_son
  real(kind=8)::dx
  real(dp),dimension(1:twotondim,1:3)::xc

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  ! Mesh spacing in that level
  dx=0.5D0**ilevel 
  do ind=1,twotondim
     iz=(ind-1)/4
     iy=(ind-1-4*iz)/2
     ix=(ind-1-2*iy-4*iz)
     if(ndim>0)xc(ind,1)=(dble(ix)-0.5D0)*dx
     if(ndim>1)xc(ind,2)=(dble(iy)-0.5D0)*dx
     if(ndim>2)xc(ind,3)=(dble(iz)-0.5D0)*dx
  end do

  ! Initialize fields to zero
!$omp parallel do private(ind,i,idim)
  do ind=1,twotondim
     do i=1,active(ilevel)%ngrid
        unew(ICELL_OF(active(ilevel)%igrid(i),ind),1)=0.0D0
     end do
     do idim=1,ndim
        do i=1,active(ilevel)%ngrid
           unew(ICELL_OF(active(ilevel)%igrid(i),ind),idim+1)=0.0D0
        end do
     end do
  end do
  ! Compute mass multipoles in each cell
  ncache=active(ilevel)%ngrid
!$omp parallel do private(igrid,ngrid)
  do igrid=1,ncache,nvector
     ngrid=MIN(nvector,ncache-igrid+1)
     call sub_multipole_fine(ilevel,igrid,ngrid,xc)
  enddo
  ! Update boundaries
  do idim=1,ndim+1
     call make_virtual_fine_dp(unew(1,idim),ilevel)
  end do

111 format('  +Entering multipole_fine for level',i2)
end subroutine multipole_fine

subroutine sub_multipole_fine(ilevel, igrid,ngrid,xc)
  use amr_commons
  use hydro_commons
  use poisson_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel
  real(dp),dimension(1:twotondim,1:3)::xc
  !-------------------------------------------------------------------
  ! This routine compute array rho (source term for Poisson equation)
  ! by first reseting array rho to zero, then 
  ! by affecting the gas density to leaf cells, and finally
  ! by performing a restriction operation for split cells.
  ! For pure particle runs, the restriction is not necessary and the
  ! routine only set rho to zero. On the other hand, for the Multigrid
  ! solver, the restriction is necessary in any case.
  !-------------------------------------------------------------------
  integer ::ind,i,icpu,ncache,igrid,ngrid,info,ibound,nx_loc
  integer ::idim,nleaf,nsplit,ix,iy,iz,ind_son,ind_grid_son,ind_cell_son
  integer,dimension(1:nvector)::ind_grid,ind_cell,ind_leaf,ind_split
  real(dp),dimension(1:nvector,1:ndim)::xx
  real(dp),dimension(1:nvector)::dd
  real(kind=8)::vol,dx,dx_loc,scale,vol_loc,mm
  real(dp),dimension(1:3)::skip_loc


  ! Mesh spacing in that level
  dx=0.5D0**ilevel 
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale
  vol_loc=dx_loc**ndim

  ! Compute mass multipoles in each cell
     do i=1,ngrid
        ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
     end do
     
     ! Loop over cells
     do ind=1,twotondim
        ! Gather cell indices
        do i=1,ngrid
           ind_cell(i)=ICELL_OF(ind_grid(i),ind)
        end do

        ! Gather leaf cells and compute cell centers
        nleaf=0
        do i=1,ngrid
           if(son(ind_cell(i))==0)then
              nleaf=nleaf+1
              ind_leaf(nleaf)=ind_cell(i)
              do idim=1,ndim
                 xx(nleaf,idim)=(xg(ind_grid(i),idim)+xc(ind,idim)-skip_loc(idim))*scale
              end do
           end if
        end do
        
        ! Compute gas multipole for leaf cells only
        if(hydro)then
           do i=1,nleaf
              mm=max(uold(ind_leaf(i),1),smallr)*vol_loc
              unew(ind_leaf(i),1)=unew(ind_leaf(i),1)+mm
           end do
           do idim=1,ndim
              do i=1,nleaf
                 mm=max(uold(ind_leaf(i),1),smallr)*vol_loc
                 unew(ind_leaf(i),idim+1)=unew(ind_leaf(i),idim+1)+mm*xx(i,idim)
              end do
           end do
        endif

        ! Add analytical density profile for leaf cells only
        if(gravity_type < 0)then           
           ! Call user defined routine rho_ana
           call rho_ana(xx,dd,dx_loc,nleaf)
           ! Scatter results to array phi
           do i=1,nleaf
              unew(ind_leaf(i),1)=unew(ind_leaf(i),1)+dd(i)*vol_loc
           end do
           do idim=1,ndim
              do i=1,nleaf
                 mm=dd(i)*vol_loc
                 unew(ind_leaf(i),idim+1)=unew(ind_leaf(i),idim+1)+mm*xx(i,idim)
              end do
           end do           
        end if

        ! Gather split cells
        nsplit=0
        do i=1,ngrid
           if(son(ind_cell(i))>0)then
              nsplit=nsplit+1
              ind_split(nsplit)=ind_cell(i)
           end if
        end do

        ! Add children multipoles
        do ind_son=1,twotondim
           do i=1,nsplit
              ind_grid_son=son(ind_split(i))
              ind_cell_son=ICELL_OF(ind_grid_son,ind_son)
              unew(ind_split(i),1)=unew(ind_split(i),1)+unew(ind_cell_son,1)
           end do
           do idim=1,ndim
              do i=1,nsplit
                 ind_grid_son=son(ind_split(i))
                 ind_cell_son=ICELL_OF(ind_grid_son,ind_son)
                 unew(ind_split(i),idim+1)=unew(ind_split(i),idim+1)+unew(ind_cell_son,idim+1)
              end do
           end do
        end do

     end do



end subroutine sub_multipole_fine
#endif
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine cic_from_multipole(ilevel)
  use amr_commons
  use hydro_commons
  use poisson_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel
  logical::multigrid
  !-------------------------------------------------------------------
  ! This routine compute array rho (source term for Poisson equation)
  ! by first reseting array rho to zero, then 
  ! by affecting the gas density to leaf cells, and finally
  ! by performing a restriction operation for split cells.
  ! For pure particle runs, the restriction is not necessary and the
  ! routine only set rho to zero. On the other hand, for the Multigrid
  ! solver, the restriction is necessary in any case.
  !-------------------------------------------------------------------
  integer ::ind,i,j,icpu,ncache,ngrid,info,ibound,nx_loc
  integer ::idim,nleaf,ix,iy,iz,igrid,ierror
#ifndef _OPENMP
  integer,dimension(1:nvector),save::ind_grid
#endif

  if(numbtot(1,ilevel)==0)return
!  call mpi_barrier(MPI_COMM_WORLD,ierror)
  if(verbose)write(*,111)ilevel


  ! Initialize density field to zero
!$omp parallel do private(icpu,ind,i)
  do icpu=1,ncpu
     do ind=1,twotondim
        do i=1,reception(icpu,ilevel)%ngrid
           rho(ICELL_OF(reception(icpu,ilevel)%igrid(i),ind))=0.0D0
        end do
     end do
  end do
!$omp parallel do private(ind,i)
  do ind=1,twotondim
     do i=1,active(ilevel)%ngrid
        rho(ICELL_OF(active(ilevel)%igrid(i),ind))=0.0D0
     end do
  end do
  ! Reset rho in physical boundaries
!$omp parallel do private(ibound,ind,i)
  do ibound=1,nboundary
     do ind=1,twotondim
        do i=1,boundary(ibound,ilevel)%ngrid
           rho(ICELL_OF(boundary(ibound,ilevel)%igrid(i),ind))=0.0
        end do
     end do
  end do
  
  if(hydro)then
     ! Perform a restriction over split cells (ilevel+1)
     ncache=active(ilevel)%ngrid
!!$omp parallel do private(igrid,ngrid)
     do igrid=1,ncache,nvector
        ! Gather nvector grids
        ngrid=MIN(nvector,ncache-igrid+1)
        call cic_cell(ilevel,igrid,ngrid)
     end do
  end if

!  call mpi_barrier(MPI_COMM_WORLD,ierror)
!  if(verbose)write(*,112)ilevel

111 format('  +Entering cic_from_multipole for level',i2)

end subroutine cic_from_multipole
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine cic_cell(ilevel,jgrid,ngrid)
  use amr_commons
  use poisson_commons
  use hydro_commons, ONLY: unew
#include "amr_index.h"
  implicit none
  integer::ngrid,ilevel,jgrid
  integer,dimension(1:nvector)::ind_grid
  !
  !
  integer::i,j,idim,ind_cell_son,np,ind_son,nx_loc,ind
  integer ,dimension(1:nvector)::ind_cell,ind_cell_father
  integer ,dimension(1:nvector,1:threetondim)::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim)::nbors_father_grids
  real(dp),dimension(1:nvector)::new_rho
  ! Particle-based arrays
  logical ,dimension(1:nvector)::ok
  real(dp),dimension(1:nvector)::mmm
  real(dp),dimension(1:nvector)::vol2
  real(dp),dimension(1:nvector,1:ndim)::x,dd,dg
  integer ,dimension(1:nvector,1:ndim)::ig,id,igg,igd,icg,icd
  real(dp),dimension(1:nvector,1:twotondim)::vol
  integer ,dimension(1:nvector,1:twotondim)::igrid,icell,indp,kg
  real(dp),dimension(1:3)::skip_loc
  real(kind=8)::dx,dx_loc,scale,vol_loc
  logical::error



  do i=1,ngrid
     ind_grid(i)=active(ilevel)%igrid(jgrid+i-1)
  end do
  
  ! Mesh spacing in that level
  dx=0.5D0**ilevel 
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale
  vol_loc=dx_loc**ndim
  np=ngrid

  ! Compute father cell index
  do i=1,ngrid
     ind_cell(i)=father(ind_grid(i))
  end do

  ! Gather 3x3x3 neighboring parent cells
  call get3cubefather(ind_cell,nbors_father_cells,nbors_father_grids,ngrid,ilevel)

  ! Loop over grid cells
  do ind_son=1,twotondim

     ! Compute pseudo particle (centre of mass) position
     do idim=1,ndim
        do j=1,np
           ind_cell_son=ICELL_OF(ind_grid(j),ind_son)
           x(j,idim)=unew(ind_cell_son,idim+1)/unew(ind_cell_son,1)
        end do
     end do
     
     ! Compute total multipole
     if(ilevel==levelmin)then
!!$omp critical
        do idim=1,ndim+1
           do j=1,np
              ind_cell_son=ICELL_OF(ind_grid(j),ind_son)
!!$omp atomic
              multipole(idim)=multipole(idim)+unew(ind_cell_son,idim)
           end do
        end do
!!$omp end critical
     endif

     ! Rescale particle position at level ilevel
     do idim=1,ndim
        do j=1,np
           x(j,idim)=x(j,idim)/scale+skip_loc(idim)
        end do
     end do
     do idim=1,ndim
        do j=1,np
           x(j,idim)=x(j,idim)-(xg(ind_grid(j),idim)-3d0*dx)
        end do
     end do
     do idim=1,ndim
        do j=1,np
           x(j,idim)=x(j,idim)/dx
        end do
     end do
     
     ! Gather particle mass
     do j=1,np
        ind_cell_son=ICELL_OF(ind_grid(j),ind_son)
        mmm(j)=unew(ind_cell_son,1)
     end do
     
     ! CIC at level ilevel (dd: right cloud boundary; dg: left cloud boundary)
     do idim=1,ndim
        do j=1,np
           dd(j,idim)=x(j,idim)+0.5D0
           id(j,idim)=dd(j,idim)
           dd(j,idim)=dd(j,idim)-id(j,idim)
           dg(j,idim)=1.0D0-dd(j,idim)
           ig(j,idim)=id(j,idim)-1
        end do
     end do
     
     ! Check for illegal moves
     error=.false.
     do idim=1,ndim
        do j=1,np
           if(x(j,idim)<0.5D0.or.x(j,idim)>5.5D0)error=.true.
        end do
     end do
     if(error)then
        write(*,*)'problem in cic'
        do idim=1,ndim
           do j=1,np
              if(x(j,idim)<0.5D0.or.x(j,idim)>5.5D0)then
                 write(*,*)x(j,1:ndim)
              endif
           end do
        end do
        stop
     end if

     ! Compute cloud volumes
#if NDIM==1
     do j=1,np
        vol(j,1)=dg(j,1)
        vol(j,2)=dd(j,1)
     end do
#endif
#if NDIM==2
     do j=1,np
        vol(j,1)=dg(j,1)*dg(j,2)
        vol(j,2)=dd(j,1)*dg(j,2)
        vol(j,3)=dg(j,1)*dd(j,2)
        vol(j,4)=dd(j,1)*dd(j,2)
     end do
#endif
#if NDIM==3
     do j=1,np
        vol(j,1)=dg(j,1)*dg(j,2)*dg(j,3)
        vol(j,2)=dd(j,1)*dg(j,2)*dg(j,3)
        vol(j,3)=dg(j,1)*dd(j,2)*dg(j,3)
        vol(j,4)=dd(j,1)*dd(j,2)*dg(j,3)
        vol(j,5)=dg(j,1)*dg(j,2)*dd(j,3)
        vol(j,6)=dd(j,1)*dg(j,2)*dd(j,3)
        vol(j,7)=dg(j,1)*dd(j,2)*dd(j,3)
        vol(j,8)=dd(j,1)*dd(j,2)*dd(j,3)
     end do
#endif
     
     ! Compute parent grids
     do idim=1,ndim
        do j=1,np
           igg(j,idim)=ig(j,idim)/2
           igd(j,idim)=id(j,idim)/2
        end do
     end do
#if NDIM==1
     do j=1,np
        kg(j,1)=1+igg(j,1)
        kg(j,2)=1+igd(j,1)
     end do
#endif
#if NDIM==2
     do j=1,np
        kg(j,1)=1+igg(j,1)+3*igg(j,2)
        kg(j,2)=1+igd(j,1)+3*igg(j,2)
        kg(j,3)=1+igg(j,1)+3*igd(j,2)
        kg(j,4)=1+igd(j,1)+3*igd(j,2)
     end do
#endif
#if NDIM==3
     do j=1,np
        kg(j,1)=1+igg(j,1)+3*igg(j,2)+9*igg(j,3)
        kg(j,2)=1+igd(j,1)+3*igg(j,2)+9*igg(j,3)
        kg(j,3)=1+igg(j,1)+3*igd(j,2)+9*igg(j,3)
        kg(j,4)=1+igd(j,1)+3*igd(j,2)+9*igg(j,3)
        kg(j,5)=1+igg(j,1)+3*igg(j,2)+9*igd(j,3)
        kg(j,6)=1+igd(j,1)+3*igg(j,2)+9*igd(j,3)
        kg(j,7)=1+igg(j,1)+3*igd(j,2)+9*igd(j,3)
        kg(j,8)=1+igd(j,1)+3*igd(j,2)+9*igd(j,3)
     end do
#endif
     do ind=1,twotondim
        do j=1,np
           igrid(j,ind)=son(nbors_father_cells(j,kg(j,ind)))
        end do
     end do
     
     ! Compute parent cell position
     do idim=1,ndim
        do j=1,np
           icg(j,idim)=ig(j,idim)-2*igg(j,idim)
           icd(j,idim)=id(j,idim)-2*igd(j,idim)
        end do
     end do
#if NDIM==1
     do j=1,np
        icell(j,1)=1+icg(j,1)
        icell(j,2)=1+icd(j,1)
     end do
#endif
#if NDIM==2
     do j=1,np
        icell(j,1)=1+icg(j,1)+2*icg(j,2)
        icell(j,2)=1+icd(j,1)+2*icg(j,2)
        icell(j,3)=1+icg(j,1)+2*icd(j,2)
        icell(j,4)=1+icd(j,1)+2*icd(j,2)
     end do
#endif
#if NDIM==3
     do j=1,np
        icell(j,1)=1+icg(j,1)+2*icg(j,2)+4*icg(j,3)
        icell(j,2)=1+icd(j,1)+2*icg(j,2)+4*icg(j,3)
        icell(j,3)=1+icg(j,1)+2*icd(j,2)+4*icg(j,3)
        icell(j,4)=1+icd(j,1)+2*icd(j,2)+4*icg(j,3)
        icell(j,5)=1+icg(j,1)+2*icg(j,2)+4*icd(j,3)
        icell(j,6)=1+icd(j,1)+2*icg(j,2)+4*icd(j,3)
        icell(j,7)=1+icg(j,1)+2*icd(j,2)+4*icd(j,3)
        icell(j,8)=1+icd(j,1)+2*icd(j,2)+4*icd(j,3)
     end do
#endif
     
     ! Compute parent cell adress
     do ind=1,twotondim
        do j=1,np
           indp(j,ind)=ICELL_OF(igrid(j,ind),icell(j,ind))
        end do
     end do
     
     ! Update mass density and number density fields
!!$omp critical
     do ind=1,twotondim
        do j=1,np
           ok(j)=igrid(j,ind)>0
        end do
        do j=1,np
           vol2(j)=mmm(j)*vol(j,ind)/vol_loc
        end do        
        do j=1,np
           if(ok(j))then
              rho(indp(j,ind))=rho(indp(j,ind))+vol2(j)
           end if
        end do
     end do
!!$omp end critical
     
  end do
  ! End loop over grid cells

end subroutine cic_cell
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine tsc_amr(ind_cell,ind_part,ind_grid_part,x0,ng,np,ilevel)
  use amr_commons
  use amr_parameters
  use pm_commons
  use poisson_commons
  use hydro_commons, ONLY: mass_sph
  implicit none
  integer::ng,np,ilevel
  integer ,dimension(1:nvector)::ind_cell,ind_grid_part,ind_part
  real(dp),dimension(1:nvector,1:ndim)::x0
  !------------------------------------------------------------------
  ! This routine computes the density field at level ilevel using
  ! the TSC scheme. Only cells that are in level ilevel
  ! are updated by the input particle list.
  !------------------------------------------------------------------

  integer::j,ind,idim,nx_loc
  real(dp)::dx,dx_loc,scale,vol_loc
  ! Grid-based arrays
  integer ,dimension(1:nvector,1:threetondim)::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim)::nbors_father_grids
  ! Particle-based arrays
  logical ,dimension(1:nvector)::ok,abandoned
  real(dp),dimension(1:nvector)::mmm
  real(dp),dimension(1:nvector)::ttt
  integer(kind=1),dimension(1:nvector)::pt_arr
  real(dp),dimension(1:nvector)::vol2
  real(dp),dimension(1:nvector,1:ndim)::x,cl,cr,cc,wl,wr,wc
  integer ,dimension(1:nvector,1:ndim)::igl,igr,igc,icl,icr,icc
  real(dp),dimension(1:nvector,1:threetondim)::vol
  integer ,dimension(1:nvector,1:threetondim)::igrid,icell,indp,kg
  real(dp),dimension(1:3)::skip_loc

  if (ndim .ne. 3)then
     write(*,*)'TSC not supported for ndim neq 3'
     call clean_stop
  end if

#if NDIM==3

  ! Mesh spacing in that level
  dx=0.5D0**ilevel 
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale
  vol_loc=dx_loc**ndim

  ! Gather neighboring father cells (should be present at anytime!)
  call get3cubefather(ind_cell,nbors_father_cells,nbors_father_grids,ng,ilevel)

  ! Rescale particle position at level ilevel
  do idim=1,ndim
     do j=1,np
        x(j,idim)=xp(ind_part(j),idim)/scale+skip_loc(idim)
     end do
  end do
  do idim=1,ndim
     do j=1,np
        x(j,idim)=x(j,idim)-x0(ind_grid_part(j),idim)
     end do
  end do
  do idim=1,ndim
     do j=1,np
        x(j,idim)=x(j,idim)/dx
     end do
  end do

  ! Gather particle mass
  do j=1,np
     mmm(j)=mp(ind_part(j))
  end do

  if(ilevel==levelmin)then
     do j=1,np
        multipole(1)=multipole(1)+mp(ind_part(j))
     end do
     do idim=1,ndim
        do j=1,np
           multipole(idim+1)=multipole(idim+1)+mp(ind_part(j))*xp(ind_part(j),idim)
        end do
     end do
  end if

  ! Initialize ttt, pt_arr (avoid implicit SAVE with OpenMP)
  do j=1,nvector
     ttt(j)=0d0
     pt_arr(j)=PTYPE_DM
  end do
  ! Gather particle birth epoch
  if(star)then
     do j=1,np
        ttt(j)=tp(ind_part(j))
     end do
  endif
  ! Gather particle type
  do j=1,np
     pt_arr(j)=ptypep(ind_part(j))
  end do

  ! Check for illegal moves
  abandoned(1:np)=.false.
  do idim=1,ndim
     do j=1,np
        if(x(j,idim)<1.0D0.or.x(j,idim)>5.0D0) abandoned(j)=.true.
     end do
  end do

  ! TSC at level ilevel; a particle contributes 
  !     to three cells in each dimension
  ! cl: position of leftmost cell centre
  ! cc: position of central cell centre
  ! cr: position of rightmost cell centre
  ! wl: weighting function for leftmost cell
  ! wc: weighting function for central cell
  ! wr: weighting function for rightmost cell
  do idim=1,ndim
     do j=1,np
        if(.not.abandoned(j)) then
           cl(j,idim)=dble(int(x(j,idim)))-0.5D0
           cc(j,idim)=dble(int(x(j,idim)))+0.5D0
           cr(j,idim)=dble(int(x(j,idim)))+1.5D0
           wl(j,idim)=0.50D0*(1.5D0-abs(x(j,idim)-cl(j,idim)))**2
           wc(j,idim)=0.75D0-          (x(j,idim)-cc(j,idim)) **2
           wr(j,idim)=0.50D0*(1.5D0-abs(x(j,idim)-cr(j,idim)))**2
        end if
     end do
  end do

  ! Compute cloud volumes
  do j=1,np
     if(.not.abandoned(j)) then
        vol(j,1 )=wl(j,1)*wl(j,2)*wl(j,3)
        vol(j,2 )=wc(j,1)*wl(j,2)*wl(j,3)
        vol(j,3 )=wr(j,1)*wl(j,2)*wl(j,3)
        vol(j,4 )=wl(j,1)*wc(j,2)*wl(j,3)
        vol(j,5 )=wc(j,1)*wc(j,2)*wl(j,3)
        vol(j,6 )=wr(j,1)*wc(j,2)*wl(j,3)
        vol(j,7 )=wl(j,1)*wr(j,2)*wl(j,3)
        vol(j,8 )=wc(j,1)*wr(j,2)*wl(j,3)
        vol(j,9 )=wr(j,1)*wr(j,2)*wl(j,3)
        vol(j,10)=wl(j,1)*wl(j,2)*wc(j,3)
        vol(j,11)=wc(j,1)*wl(j,2)*wc(j,3)
        vol(j,12)=wr(j,1)*wl(j,2)*wc(j,3)
        vol(j,13)=wl(j,1)*wc(j,2)*wc(j,3)
        vol(j,14)=wc(j,1)*wc(j,2)*wc(j,3)
        vol(j,15)=wr(j,1)*wc(j,2)*wc(j,3)
        vol(j,16)=wl(j,1)*wr(j,2)*wc(j,3)
        vol(j,17)=wc(j,1)*wr(j,2)*wc(j,3)
        vol(j,18)=wr(j,1)*wr(j,2)*wc(j,3)
        vol(j,19)=wl(j,1)*wl(j,2)*wr(j,3)
        vol(j,20)=wc(j,1)*wl(j,2)*wr(j,3)
        vol(j,21)=wr(j,1)*wl(j,2)*wr(j,3)
        vol(j,22)=wl(j,1)*wc(j,2)*wr(j,3)
        vol(j,23)=wc(j,1)*wc(j,2)*wr(j,3)
        vol(j,24)=wr(j,1)*wc(j,2)*wr(j,3)
        vol(j,25)=wl(j,1)*wr(j,2)*wr(j,3)
        vol(j,26)=wc(j,1)*wr(j,2)*wr(j,3)
        vol(j,27)=wr(j,1)*wr(j,2)*wr(j,3)
     end if
  end do
        
  ! Compute parent grids
  do idim=1,ndim
     do j=1,np
        if(.not.abandoned(j)) then
           igl(j,idim)=(int(cl(j,idim)))/2
           igc(j,idim)=(int(cc(j,idim)))/2
           igr(j,idim)=(int(cr(j,idim)))/2
        end if
     end do
  end do
  do j=1,np
     if(.not.abandoned(j)) then
        kg(j,1 )=1+igl(j,1)+3*igl(j,2)+9*igl(j,3)
        kg(j,2 )=1+igc(j,1)+3*igl(j,2)+9*igl(j,3)
        kg(j,3 )=1+igr(j,1)+3*igl(j,2)+9*igl(j,3)
        kg(j,4 )=1+igl(j,1)+3*igc(j,2)+9*igl(j,3)
        kg(j,5 )=1+igc(j,1)+3*igc(j,2)+9*igl(j,3)
        kg(j,6 )=1+igr(j,1)+3*igc(j,2)+9*igl(j,3)
        kg(j,7 )=1+igl(j,1)+3*igr(j,2)+9*igl(j,3)
        kg(j,8 )=1+igc(j,1)+3*igr(j,2)+9*igl(j,3)
        kg(j,9 )=1+igr(j,1)+3*igr(j,2)+9*igl(j,3)
        kg(j,10)=1+igl(j,1)+3*igl(j,2)+9*igc(j,3)
        kg(j,11)=1+igc(j,1)+3*igl(j,2)+9*igc(j,3)
        kg(j,12)=1+igr(j,1)+3*igl(j,2)+9*igc(j,3)
        kg(j,13)=1+igl(j,1)+3*igc(j,2)+9*igc(j,3)
        kg(j,14)=1+igc(j,1)+3*igc(j,2)+9*igc(j,3)
        kg(j,15)=1+igr(j,1)+3*igc(j,2)+9*igc(j,3)
        kg(j,16)=1+igl(j,1)+3*igr(j,2)+9*igc(j,3)
        kg(j,17)=1+igc(j,1)+3*igr(j,2)+9*igc(j,3)
        kg(j,18)=1+igr(j,1)+3*igr(j,2)+9*igc(j,3)
        kg(j,19)=1+igl(j,1)+3*igl(j,2)+9*igr(j,3)
        kg(j,20)=1+igc(j,1)+3*igl(j,2)+9*igr(j,3)
        kg(j,21)=1+igr(j,1)+3*igl(j,2)+9*igr(j,3)
        kg(j,22)=1+igl(j,1)+3*igc(j,2)+9*igr(j,3)
        kg(j,23)=1+igc(j,1)+3*igc(j,2)+9*igr(j,3)
        kg(j,24)=1+igr(j,1)+3*igc(j,2)+9*igr(j,3)
        kg(j,25)=1+igl(j,1)+3*igr(j,2)+9*igr(j,3)
        kg(j,26)=1+igc(j,1)+3*igr(j,2)+9*igr(j,3)
        kg(j,27)=1+igr(j,1)+3*igr(j,2)+9*igr(j,3)
     end if
  end do
  do ind=1,threetondim
     do j=1,np
        igrid(j,ind)=son(nbors_father_cells(ind_grid_part(j),kg(j,ind)))
     end do
  end do

  ! Compute parent cell position
  do idim=1,ndim
     do j=1,np
        if(.not.abandoned(j)) then
           icl(j,idim)=int(cl(j,idim))-2*igl(j,idim)
           icc(j,idim)=int(cc(j,idim))-2*igc(j,idim)
           icr(j,idim)=int(cr(j,idim))-2*igr(j,idim)
        end if
     end do
  end do
  do j=1,np
     if(.not.abandoned(j)) then
        icell(j,1 )=1+icl(j,1)+2*icl(j,2)+4*icl(j,3)
        icell(j,2 )=1+icc(j,1)+2*icl(j,2)+4*icl(j,3)
        icell(j,3 )=1+icr(j,1)+2*icl(j,2)+4*icl(j,3)
        icell(j,4 )=1+icl(j,1)+2*icc(j,2)+4*icl(j,3)
        icell(j,5 )=1+icc(j,1)+2*icc(j,2)+4*icl(j,3)
        icell(j,6 )=1+icr(j,1)+2*icc(j,2)+4*icl(j,3)
        icell(j,7 )=1+icl(j,1)+2*icr(j,2)+4*icl(j,3)
        icell(j,8 )=1+icc(j,1)+2*icr(j,2)+4*icl(j,3)
        icell(j,9 )=1+icr(j,1)+2*icr(j,2)+4*icl(j,3)
        icell(j,10)=1+icl(j,1)+2*icl(j,2)+4*icc(j,3)
        icell(j,11)=1+icc(j,1)+2*icl(j,2)+4*icc(j,3)
        icell(j,12)=1+icr(j,1)+2*icl(j,2)+4*icc(j,3)
        icell(j,13)=1+icl(j,1)+2*icc(j,2)+4*icc(j,3)
        icell(j,14)=1+icc(j,1)+2*icc(j,2)+4*icc(j,3)
        icell(j,15)=1+icr(j,1)+2*icc(j,2)+4*icc(j,3)
        icell(j,16)=1+icl(j,1)+2*icr(j,2)+4*icc(j,3)
        icell(j,17)=1+icc(j,1)+2*icr(j,2)+4*icc(j,3)
        icell(j,18)=1+icr(j,1)+2*icr(j,2)+4*icc(j,3)
        icell(j,19)=1+icl(j,1)+2*icl(j,2)+4*icr(j,3)
        icell(j,20)=1+icc(j,1)+2*icl(j,2)+4*icr(j,3)
        icell(j,21)=1+icr(j,1)+2*icl(j,2)+4*icr(j,3)
        icell(j,22)=1+icl(j,1)+2*icc(j,2)+4*icr(j,3)
        icell(j,23)=1+icc(j,1)+2*icc(j,2)+4*icr(j,3)
        icell(j,24)=1+icr(j,1)+2*icc(j,2)+4*icr(j,3)
        icell(j,25)=1+icl(j,1)+2*icr(j,2)+4*icr(j,3)
        icell(j,26)=1+icc(j,1)+2*icr(j,2)+4*icr(j,3)
        icell(j,27)=1+icr(j,1)+2*icr(j,2)+4*icr(j,3)
     end if
  end do

  ! Compute parent cell adress
  do ind=1,threetondim
     do j=1,np
        if(.not.abandoned(j)) then
           indp(j,ind)=ICELL_OF(igrid(j,ind),icell(j,ind))
        end if
     end do
  end do

  ! Update mass density and number density fields
  do ind=1,threetondim

     do j=1,np
        if(.not.abandoned(j)) then
           ok(j)=igrid(j,ind)>0
        end if
     end do

     do j=1,np
        if(.not.abandoned(j)) then
           vol2(j)=mmm(j)*vol(j,ind)/vol_loc
        end if
     end do

     if(cic_levelmax==0.or.ilevel<=cic_levelmax) then
        do j=1,np
           if(ok(j).and.(.not.abandoned(j))) then
              rho(indp(j,ind))=rho(indp(j,ind))+vol2(j)
           end if
        end do
     else if(ilevel>cic_levelmax) then
        do j=1,np
           if(ok(j).and.(pt_arr(j)==PTYPE_STAR).and.(.not.abandoned(j))) then
              rho(indp(j,ind))=rho(indp(j,ind))+vol2(j)
           end if
        end do
     endif

     if(ilevel==cic_levelmax)then
        do j=1,np
           if(ok(j).and.(pt_arr(j)/=PTYPE_STAR).and.(.not.abandoned(j)))then
              rho_top(indp(j,ind))=rho_top(indp(j,ind))+vol2(j)
           end if
        end do
     endif

     do j=1,np
        if(.not.abandoned(j)) then
           vol2(j)=vol(j,ind)
        end if
     end do

     ! Remove test particles for static runs
     if(static) then
        do j=1,np
           if(.not.abandoned(j)) then
              ok(j)=ok(j).and.(mmm(j)>0.0)
           end if
        end do
     endif

     ! Remove massive dark matter particle
     if(mass_cut_refine>0.0) then
        do j=1,np
           if(pt_arr(j)/=PTYPE_STAR.and.(.not.abandoned(j))) then
              ok(j)=ok(j).and.mmm(j)<mass_cut_refine
           endif
        end do
     endif

     ! For low mass baryon particles
     if(star) then
        do j=1,np
           if(pt_arr(j)==PTYPE_STAR.and.(.not.abandoned(j))) then
              vol2(j)=vol2(j)*mmm(j)/mass_sph
           endif
        end do
     endif

     if(cic_levelmax==0.or.ilevel<cic_levelmax) then
        do j=1,np
           if(ok(j).and.(.not.abandoned(j))) then
              phi(indp(j,ind))=phi(indp(j,ind))+vol2(j)
           end if
        end do
     else if(ilevel>=cic_levelmax) then
        do j=1,np
           if(ok(j).and.(pt_arr(j)==PTYPE_STAR).and.(.not.abandoned(j))) then
              phi(indp(j,ind))=phi(indp(j,ind))+vol2(j)
           end if
        end do
     endif

  end do
#endif
end subroutine tsc_amr
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine tsc_from_multipole(ilevel)
  use amr_commons
  use hydro_commons
  use poisson_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel
  logical::multigrid
  !-------------------------------------------------------------------
  ! This routine compute array rho (source term for Poisson equation)
  ! by first reseting array rho to zero, then 
  ! by affecting the gas density to leaf cells, and finally
  ! by performing a restriction operation for split cells.
  ! For pure particle runs, the restriction is not necessary and the
  ! routine only set rho to zero. On the other hand, for the Multigrid
  ! solver, the restriction is necessary in any case.
  !-------------------------------------------------------------------
  integer ::ind,i,j,icpu,ncache,ngrid,info,ibound,nx_loc
  integer ::idim,nleaf,ix,iy,iz,igrid
  integer,dimension(1:nvector),save::ind_grid

#if NDIM==3

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  ! Initialize density field to zero
  do icpu=1,ncpu
     do ind=1,twotondim
        do i=1,reception(icpu,ilevel)%ngrid
           rho(ICELL_OF(reception(icpu,ilevel)%igrid(i),ind))=0.0D0
        end do
     end do
  end do
  do ind=1,twotondim
     do i=1,active(ilevel)%ngrid
        rho(ICELL_OF(active(ilevel)%igrid(i),ind))=0.0D0
     end do
  end do
  ! Reset rho in physical boundaries
  do ibound=1,nboundary
     do ind=1,twotondim
        do i=1,boundary(ibound,ilevel)%ngrid
           rho(ICELL_OF(boundary(ibound,ilevel)%igrid(i),ind))=0.0
        end do
     end do
  end do
  
  if(hydro)then
     ! Perform a restriction over split cells (ilevel+1)
     ncache=active(ilevel)%ngrid
     do igrid=1,ncache,nvector
        ! Gather nvector grids
        ngrid=MIN(nvector,ncache-igrid+1)
        do i=1,ngrid
           ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
        end do
        call tsc_cell(ind_grid,ngrid,ilevel)
     end do
  end if
#endif
111 format('   Entering tsc_from_multipole for level',i2)

end subroutine tsc_from_multipole
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine tsc_cell(ind_grid,ngrid,ilevel)
  use amr_commons
  use poisson_commons
  use hydro_commons, ONLY: unew
#include "amr_index.h"
  implicit none
  integer::ngrid,ilevel
  integer,dimension(1:nvector)::ind_grid
  !
  !
  integer::i,j,idim,ind_cell_son,np,ind_son,nx_loc,ind
  integer ,dimension(1:nvector),save::ind_cell,ind_cell_father
  integer ,dimension(1:nvector,1:threetondim),save::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim),save::nbors_father_grids
  real(dp),dimension(1:nvector),save::new_rho
  ! Particle-based arrays
  logical ,dimension(1:nvector),save::ok
  real(dp),dimension(1:nvector),save::mmm,ttt
  real(dp),dimension(1:nvector),save::vol2
  real(dp),dimension(1:nvector,1:ndim),save::x,cl,cr,cc,wl,wr,wc
  integer ,dimension(1:nvector,1:ndim),save::igl,igr,igc,icl,icr,icc
  real(dp),dimension(1:nvector,1:threetondim),save::vol
  integer ,dimension(1:nvector,1:threetondim),save::igrid,icell,indp,kg
  real(dp),dimension(1:3)::skip_loc
  real(kind=8)::dx,dx_loc,scale,vol_loc
  logical::error

#if NDIM==3 

  ! Mesh spacing in that level
  dx=0.5D0**ilevel 
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale
  vol_loc=dx_loc**ndim
  np=ngrid

  ! Compute father cell index
  do i=1,ngrid
     ind_cell(i)=father(ind_grid(i))
  end do

  ! Gather 3x3x3 neighboring parent cells
  call get3cubefather(ind_cell,nbors_father_cells,nbors_father_grids,ngrid,ilevel)

  ! Loop over grid cells
  do ind_son=1,twotondim

     ! Compute pseudo particle (centre of mass) position
     do idim=1,ndim
        do j=1,np
           ind_cell_son=ICELL_OF(ind_grid(j),ind_son)
           x(j,idim)=unew(ind_cell_son,idim+1)/unew(ind_cell_son,1)
        end do
     end do
     
     ! Compute total multipole
     if(ilevel==levelmin)then
        do idim=1,ndim+1
           do j=1,np
              ind_cell_son=ICELL_OF(ind_grid(j),ind_son)
              multipole(idim)=multipole(idim)+unew(ind_cell_son,idim)
           end do
        end do
     endif

     ! Rescale particle position at level ilevel
     do idim=1,ndim
        do j=1,np
           x(j,idim)=x(j,idim)/scale+skip_loc(idim)
        end do
     end do
     do idim=1,ndim
        do j=1,np
           x(j,idim)=x(j,idim)-(xg(ind_grid(j),idim)-3d0*dx)
        end do
     end do
     do idim=1,ndim
        do j=1,np
           x(j,idim)=x(j,idim)/dx
        end do
     end do
     
     ! Gather particle mass
     do j=1,np
        ind_cell_son=ICELL_OF(ind_grid(j),ind_son)
        mmm(j)=unew(ind_cell_son,1)
     end do
     
     ! TSC at level ilevel; a particle contributes 
     !     to three cells in each dimension
     ! cl: position of leftmost cell centre
     ! cc: position of central cell centre
     ! cr: position of rightmost cell centre
     ! wl: weighting function for leftmost cell
     ! wc: weighting function for central cell
     ! wr: weighting function for rightmost cell
     do idim=1,ndim
        do j=1,np
           cl(j,idim)=dble(int(x(j,idim)))-0.5D0
           cc(j,idim)=dble(int(x(j,idim)))+0.5D0
           cr(j,idim)=dble(int(x(j,idim)))+1.5D0
           wl(j,idim)=0.50D0*(1.5D0-abs(x(j,idim)-cl(j,idim)))**2
           wc(j,idim)=0.75D0-          (x(j,idim)-cc(j,idim)) **2
           wr(j,idim)=0.50D0*(1.5D0-abs(x(j,idim)-cr(j,idim)))**2
        end do
     end do
     
     ! Check for illegal moves
     error=.false.
     do idim=1,ndim
        do j=1,np
           if(x(j,idim)<1.0D0.or.x(j,idim)>5.0D0)error=.true.
        end do
     end do
     if(error)then
        write(*,*)'problem in tsc_cell'
        do idim=1,ndim
           do j=1,np
              if(x(j,idim)<1.0D0.or.x(j,idim)>5.0D0)then
                 write(*,*)x(j,1:ndim)
              endif
           end do
        end do
        stop
     end if

     ! Compute cloud volumes
     do j=1,np
        vol(j,1 )=wl(j,1)*wl(j,2)*wl(j,3)
        vol(j,2 )=wc(j,1)*wl(j,2)*wl(j,3)
        vol(j,3 )=wr(j,1)*wl(j,2)*wl(j,3)
        vol(j,4 )=wl(j,1)*wc(j,2)*wl(j,3)
        vol(j,5 )=wc(j,1)*wc(j,2)*wl(j,3)
        vol(j,6 )=wr(j,1)*wc(j,2)*wl(j,3)
        vol(j,7 )=wl(j,1)*wr(j,2)*wl(j,3)
        vol(j,8 )=wc(j,1)*wr(j,2)*wl(j,3)
        vol(j,9 )=wr(j,1)*wr(j,2)*wl(j,3)
        vol(j,10)=wl(j,1)*wl(j,2)*wc(j,3)
        vol(j,11)=wc(j,1)*wl(j,2)*wc(j,3)
        vol(j,12)=wr(j,1)*wl(j,2)*wc(j,3)
        vol(j,13)=wl(j,1)*wc(j,2)*wc(j,3)
        vol(j,14)=wc(j,1)*wc(j,2)*wc(j,3)
        vol(j,15)=wr(j,1)*wc(j,2)*wc(j,3)
        vol(j,16)=wl(j,1)*wr(j,2)*wc(j,3)
        vol(j,17)=wc(j,1)*wr(j,2)*wc(j,3)
        vol(j,18)=wr(j,1)*wr(j,2)*wc(j,3)
        vol(j,19)=wl(j,1)*wl(j,2)*wr(j,3)
        vol(j,20)=wc(j,1)*wl(j,2)*wr(j,3)
        vol(j,21)=wr(j,1)*wl(j,2)*wr(j,3)
        vol(j,22)=wl(j,1)*wc(j,2)*wr(j,3)
        vol(j,23)=wc(j,1)*wc(j,2)*wr(j,3)
        vol(j,24)=wr(j,1)*wc(j,2)*wr(j,3)
        vol(j,25)=wl(j,1)*wr(j,2)*wr(j,3)
        vol(j,26)=wc(j,1)*wr(j,2)*wr(j,3)
        vol(j,27)=wr(j,1)*wr(j,2)*wr(j,3)
     end do

     ! Compute parent grids
     do idim=1,ndim
        do j=1,np
           igl(j,idim)=(int(cl(j,idim)))/2
           igc(j,idim)=(int(cc(j,idim)))/2
           igr(j,idim)=(int(cr(j,idim)))/2
        end do
     end do
     do j=1,np
        kg(j,1 )=1+igl(j,1)+3*igl(j,2)+9*igl(j,3)
        kg(j,2 )=1+igc(j,1)+3*igl(j,2)+9*igl(j,3)
        kg(j,3 )=1+igr(j,1)+3*igl(j,2)+9*igl(j,3)
        kg(j,4 )=1+igl(j,1)+3*igc(j,2)+9*igl(j,3)
        kg(j,5 )=1+igc(j,1)+3*igc(j,2)+9*igl(j,3)
        kg(j,6 )=1+igr(j,1)+3*igc(j,2)+9*igl(j,3)
        kg(j,7 )=1+igl(j,1)+3*igr(j,2)+9*igl(j,3)
        kg(j,8 )=1+igc(j,1)+3*igr(j,2)+9*igl(j,3)
        kg(j,9 )=1+igr(j,1)+3*igr(j,2)+9*igl(j,3)
        kg(j,10)=1+igl(j,1)+3*igl(j,2)+9*igc(j,3)
        kg(j,11)=1+igc(j,1)+3*igl(j,2)+9*igc(j,3)
        kg(j,12)=1+igr(j,1)+3*igl(j,2)+9*igc(j,3)
        kg(j,13)=1+igl(j,1)+3*igc(j,2)+9*igc(j,3)
        kg(j,14)=1+igc(j,1)+3*igc(j,2)+9*igc(j,3)
        kg(j,15)=1+igr(j,1)+3*igc(j,2)+9*igc(j,3)
        kg(j,16)=1+igl(j,1)+3*igr(j,2)+9*igc(j,3)
        kg(j,17)=1+igc(j,1)+3*igr(j,2)+9*igc(j,3)
        kg(j,18)=1+igr(j,1)+3*igr(j,2)+9*igc(j,3)
        kg(j,19)=1+igl(j,1)+3*igl(j,2)+9*igr(j,3)
        kg(j,20)=1+igc(j,1)+3*igl(j,2)+9*igr(j,3)
        kg(j,21)=1+igr(j,1)+3*igl(j,2)+9*igr(j,3)
        kg(j,22)=1+igl(j,1)+3*igc(j,2)+9*igr(j,3)
        kg(j,23)=1+igc(j,1)+3*igc(j,2)+9*igr(j,3)
        kg(j,24)=1+igr(j,1)+3*igc(j,2)+9*igr(j,3)
        kg(j,25)=1+igl(j,1)+3*igr(j,2)+9*igr(j,3)
        kg(j,26)=1+igc(j,1)+3*igr(j,2)+9*igr(j,3)
        kg(j,27)=1+igr(j,1)+3*igr(j,2)+9*igr(j,3)
     end do
     do ind=1,threetondim
        do j=1,np
           igrid(j,ind)=son(nbors_father_cells(j,kg(j,ind)))
        end do
     end do
     
 ! Compute parent cell position
     do idim=1,ndim
        do j=1,np
           icl(j,idim)=int(cl(j,idim))-2*igl(j,idim)
           icc(j,idim)=int(cc(j,idim))-2*igc(j,idim)
           icr(j,idim)=int(cr(j,idim))-2*igr(j,idim)
        end do
     end do
     do j=1,np
        icell(j,1 )=1+icl(j,1)+2*icl(j,2)+4*icl(j,3)
        icell(j,2 )=1+icc(j,1)+2*icl(j,2)+4*icl(j,3)
        icell(j,3 )=1+icr(j,1)+2*icl(j,2)+4*icl(j,3)
        icell(j,4 )=1+icl(j,1)+2*icc(j,2)+4*icl(j,3)
        icell(j,5 )=1+icc(j,1)+2*icc(j,2)+4*icl(j,3)
        icell(j,6 )=1+icr(j,1)+2*icc(j,2)+4*icl(j,3)
        icell(j,7 )=1+icl(j,1)+2*icr(j,2)+4*icl(j,3)
        icell(j,8 )=1+icc(j,1)+2*icr(j,2)+4*icl(j,3)
        icell(j,9 )=1+icr(j,1)+2*icr(j,2)+4*icl(j,3)
        icell(j,10)=1+icl(j,1)+2*icl(j,2)+4*icc(j,3)
        icell(j,11)=1+icc(j,1)+2*icl(j,2)+4*icc(j,3)
        icell(j,12)=1+icr(j,1)+2*icl(j,2)+4*icc(j,3)
        icell(j,13)=1+icl(j,1)+2*icc(j,2)+4*icc(j,3)
        icell(j,14)=1+icc(j,1)+2*icc(j,2)+4*icc(j,3)
        icell(j,15)=1+icr(j,1)+2*icc(j,2)+4*icc(j,3)
        icell(j,16)=1+icl(j,1)+2*icr(j,2)+4*icc(j,3)
        icell(j,17)=1+icc(j,1)+2*icr(j,2)+4*icc(j,3)
        icell(j,18)=1+icr(j,1)+2*icr(j,2)+4*icc(j,3)
        icell(j,19)=1+icl(j,1)+2*icl(j,2)+4*icr(j,3)
        icell(j,20)=1+icc(j,1)+2*icl(j,2)+4*icr(j,3)
        icell(j,21)=1+icr(j,1)+2*icl(j,2)+4*icr(j,3)
        icell(j,22)=1+icl(j,1)+2*icc(j,2)+4*icr(j,3)
        icell(j,23)=1+icc(j,1)+2*icc(j,2)+4*icr(j,3)
        icell(j,24)=1+icr(j,1)+2*icc(j,2)+4*icr(j,3)
        icell(j,25)=1+icl(j,1)+2*icr(j,2)+4*icr(j,3)
        icell(j,26)=1+icc(j,1)+2*icr(j,2)+4*icr(j,3)
        icell(j,27)=1+icr(j,1)+2*icr(j,2)+4*icr(j,3)
     end do
     
     ! Compute parent cell adress
     do ind=1,threetondim
        do j=1,np
           indp(j,ind)=ICELL_OF(igrid(j,ind),icell(j,ind))
        end do
     end do
    
     ! Update mass density and number density fields
     do ind=1,twotondim
        do j=1,np
           ok(j)=igrid(j,ind)>0
        end do
        do j=1,np
           vol2(j)=mmm(j)*vol(j,ind)/vol_loc
        end do        
        do j=1,np
           if(ok(j))then
              rho(indp(j,ind))=rho(indp(j,ind))+vol2(j)
           end if
        end do
     end do
     
  end do
  ! End loop over grid cells
#endif
end subroutine tsc_cell
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine fpr_smooth_rho(ilevel)
  !-----------------------------------------------------------------
  ! FPR Poisson source smoothing (Gnedin 2016, Appendix A).
  ! In the transition level where dx_phys < dr_proper < 2*dx_phys,
  ! smooth rho by mixing with sibling cell average:
  !   w = log2(dr_proper / dx_phys),  0 < w < 1
  !   rho_new = (1-w)*rho + w*rho_siblings_avg
  ! The 8 sibling cells share the same parent grid, so their
  ! average approximates the parent-level density.
  !-----------------------------------------------------------------
  use amr_commons
  use poisson_commons
#include "amr_index.h"
  implicit none
  integer,intent(in)::ilevel

  integer::i,ind,jnd,nx_loc
  real(dp)::dx,dx_loc,scale,dx_phys_kpc,w_fpr,rho_avg
  real(dp)::rho_siblings(8)
  integer::igrid_amr

  ! Compute physical cell size in kpc
  dx = 0.5d0**ilevel
  nx_loc = icoarse_max - icoarse_min + 1
  scale = boxlen / dble(nx_loc)
  dx_loc = dx * scale
  dx_phys_kpc = dx_loc * aexp * boxlen_ini * 1000.0d0 / (h0 / 100.0d0)

  ! Only smooth in transition band: dx_phys < dr_proper < 2*dx_phys
  if(dx_phys_kpc >= dr_proper) return     ! no FPR needed at this level
  if(2.0d0*dx_phys_kpc <= dr_proper) return  ! fully suppressed, no smoothing

  ! Smoothing weight: w = log2(dr_proper / dx_phys)
  w_fpr = log(dr_proper / dx_phys_kpc) / log(2.0d0)
  w_fpr = max(0.0d0, min(1.0d0, w_fpr))

  ! Loop over active grids and smooth rho using sibling average
!$omp parallel do private(i,igrid_amr,rho_siblings,jnd,rho_avg,ind)
  do i=1,active(ilevel)%ngrid
     igrid_amr = active(ilevel)%igrid(i)
     ! Gather 8 sibling cell densities
     do jnd=1,twotondim
        rho_siblings(jnd) = rho(ICELL_OF(igrid_amr,jnd))
     end do
     rho_avg = sum(rho_siblings) / dble(twotondim)
     ! Apply smoothing to each cell
     do ind=1,twotondim
        rho(ICELL_OF(igrid_amr,ind)) = (1.0d0-w_fpr)*rho(ICELL_OF(igrid_amr,ind)) + w_fpr*rho_avg
     end do
  end do

  ! Update boundaries after smoothing
  call make_virtual_fine_dp(rho(1),ilevel)

end subroutine fpr_smooth_rho
