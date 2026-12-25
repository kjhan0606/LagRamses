subroutine newdt_fine(ilevel)
  use pm_commons
  use amr_commons
  use hydro_commons
  use poisson_commons, ONLY: gravity_type
  use fdm_commons, ONLY: hbar_code
  use fdm_fine_wave, ONLY: fdm_fine_dt, fdm_fine_totals
#ifdef RT
  use rt_parameters, ONLY: rt_advect, rt_nsubcycle
#endif
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel
  !-----------------------------------------------------------
  ! This routine compute the time step using 3 constraints:
  ! 1- a Courant-type condition using particle velocity
  ! 2- the gravity free-fall time
  ! 3- configurable maximum fractional variation for aexp
  ! 4- maximum step time for ATON
  ! This routine also compute the particle kinetic energy.
  !-----------------------------------------------------------
  integer::igrid,jgrid,ipart,jpart,nx_loc
  integer::npart1,ip,info,ilev,iout_frw
#ifndef _OPENMP
  integer,dimension(1:nvector),save::ind_part
#else
  integer, dimension(:), allocatable:: nparticles, ptrhead
  integer mythread, nthreads,nwork,icount,jcount,npart3,subnump
  common /openmpthreads/ mythread, nthreads
!$omp threadprivate(/openmpthreads/)
#endif

  real(kind=8)::dt_loc,dt_all,ekin_loc,ekin_all,dt_acc_min,dt_to_out,tau_out
  real(kind=8)::dt_match_floor
  real(kind=8)::idt_loc,iekin_loc
  real(kind=8)::jdt_loc,jekin_loc
  real(dp)::tff,fourpi,threepi2
  real(dp)::aton_time_step,dt_aton,dt_rt
  real(dp)::dx_min,dx,scale,dt_fact,limiting_dt_fact
  real(dp)::dx_fdm,k2_nyq,k2_eff,k2_dB,dt_acc,dt_nyq,dt_adv
  real(dp)::dtheta_max,c1_max,eps_c1,dt_qp
  real(dp)::fdm_m_tot,fdm_ekin_add,fdm_epot_tmp,fdm_rmax_tmp,fdm_fast_tmp
  logical::highest_level
  real(dp)::sidm_dt_before,sidm_dt_candidate
  integer::sidm_dt_invalid
  real(dp)::sidm_scale_l,sidm_scale_t,sidm_scale_d,sidm_scale_v
  real(dp)::sidm_scale_nH,sidm_scale_T2,sidm_dt_rate

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

#ifdef _OPENMP
!$omp parallel
  mythread = omp_get_thread_num()
  nthreads = omp_get_num_threads()
!$omp end parallel
  allocate(ptrhead(0:nthreads-1), nparticles(0:nthreads-1))
#endif


  threepi2=3.0d0*ACOS(-1.0d0)**2

  ! Save old time step
  dtold(ilevel)=dtnew(ilevel)

  ! Maximum time step
  dtnew(ilevel)=boxlen/smallc
  if(poisson.and.gravity_type<=0)then
     fourpi=4.0d0*ACOS(-1.0d0)
     if(cosmo)fourpi=1.5d0*omega_m*aexp
     tff=sqrt(threepi2/8./fourpi/rho_max(ilevel))
     dtnew(ilevel)=MIN(dtnew(ilevel),courant_factor*tff)
  end if
  if(cosmo)then
     dtnew(ilevel)=MIN(dtnew(ilevel),aexp_step_limit/hexp)
  end if
  ! Land the coarse step on the next requested cosmological output epoch.
  ! Invert the same piecewise-linear a(tau) table used by update_time, rather
  ! than estimating the interval from the local Hubble rate.  The latter can
  ! noticeably overshoot aout when the DMO timestep is large.  Keep the old
  ! FDM switch as a backward-compatible alias for the general match_aout.
  if(cosmo .and. ilevel==levelmin .and. iout<=noutput .and. &
       & (match_aout .or. (use_fdm .and. fdm_match_aout)))then
     if(aout(iout)>aexp .and. aout(iout)<=aexp_frw(0))then
        iout_frw=1
        do while(aexp_frw(iout_frw)>aout(iout) .and. iout_frw<n_frw)
           iout_frw=iout_frw+1
        end do
        tau_out=tau_frw(iout_frw) * &
             & (aout(iout)-aexp_frw(iout_frw-1)) / &
             & (aexp_frw(iout_frw)-aexp_frw(iout_frw-1)) + &
             & tau_frw(iout_frw-1) * &
             & (aout(iout)-aexp_frw(iout_frw)) / &
             & (aexp_frw(iout_frw-1)-aexp_frw(iout_frw))
        ! Bias the output landing past the requested epoch by roundoff
        ! only. Even a normal-sized interval can land just below aout
        ! after inverse table interpolation and AMR subcycling. A floor
        ! on the remaining interval alone then schedules a second step
        ! whose proper-time endpoints can coincide or reverse.
        dt_to_out=(tau_out-t)*(1.0d0+1.0d-12)
        dt_match_floor=2.0d0*(nearest(t,1.0d0)-t)
        do ilev=levelmin,nlevelmax-1
           dt_match_floor=dt_match_floor*dble(max(1,nsubcycle(ilev)))
        end do
        dt_to_out=max(0.0d0,dt_to_out)+dt_match_floor
        if(dt_to_out>0.0d0) dtnew(ilevel)=MIN(dtnew(ilevel),dt_to_out)
     end if
  end if
  ! HJM CFL debug: after gravity+cosmo constraints
  if(myid==1 .and. nstep_coarse_old < 36 .and. ilevel==levelmin &
     .and. fdm_use_hjm) then
     write(*,'(" HJM_CFL[grav]: dt=",1PE12.5," tff=",1PE12.5," hexp=",1PE12.5)') &
          dtnew(ilevel), courant_factor*tff, aexp_step_limit/hexp
  end if
  ! FDM kinetic timestep (supercomoving time: no aexp factors in code units).
  ! The classic CFL dt < fdm_courant*dx^2/(6*hbar)
  ! is the worst case: it equals fdm_courant/(hbar*k2) with k2 = 6/dx^2,
  ! the 7-point stencil's max eigenvalue (~Nyquist). Two knobs relax it:
  !   fdm_kinetic=1 (Crank-Nicolson): fine levels are unconditionally STABLE,
  !       so they need no dx^2 limit (only the base, spectral, sets accuracy).
  !   fdm_hybrid=.true. (Madelung/de Broglie): replace the Nyquist k2 by the
  !       actual max |grad theta|^2 in the field (capped at Nyquist). Smooth
  !       (fluid-like) regions have small k -> large dt; dt tightens adaptively
  !       only where quantum interference (high phase gradient) appears.
  ! Default (fdm_kinetic=0, fdm_hybrid=.false.) reproduces the original CFL
  ! at every level, byte-for-byte.
  if(use_fdm .and. hbar_code > 0.0d0)then
     dx_fdm  = 0.5d0**ilevel*boxlen/dble(icoarse_max-icoarse_min+1)
     k2_nyq  = 6.0d0/dx_fdm**2

     if(fdm_kinetic == 2 .and. .not. fdm_use_hjm)then
        ! CosmoLag-style composite 4th-order wave: global synchronized dt limit
        ! evaluated once at the finest active level (propagated up since nsubcycle=1).
        if(ilevel == nlevelmax .or. numbtot(1, min(ilevel + 1, nlevelmax)) == 0)then
           dt_acc = fdm_fine_dt(ilevel)
           dtnew(ilevel) = MIN(dtnew(ilevel), dt_acc)
           call fdm_fine_totals(fdm_m_tot, fdm_ekin_add, fdm_epot_tmp, &
                fdm_rmax_tmp, fdm_fast_tmp)
           ekin_tot = ekin_tot + fdm_ekin_add
        end if
     else if(fdm_use_hjm .and. ilevel < fdm_first_wave_level)then
        ! HJM fluid level: advection CFL from Madelung velocity
        call fdm_vmax_level(ilevel, dtheta_max)
        dt_adv = huge(1.0d0)
        if(dtheta_max > 0.0d0) then
           dt_adv = fdm_courant * dx_fdm &
                / (hbar_code * dtheta_max)
           dtnew(ilevel) = MIN(dtnew(ilevel), dt_adv)
        end if
        if(fdm_hjm_qp) then
           ! QP is a Schrodinger diffusion term: bound by the Nyquist quantum CFL (dt_nyq form)
           dt_qp = fdm_courant / (hbar_code * k2_nyq)
           dtnew(ilevel) = MIN(dtnew(ilevel), dt_qp)
        end if
        if(myid==1 .and. nstep_coarse_old < 36 .and. ilevel==levelmin) then
           write(*,'(" HJM_CFL[fdm]: dtheta=",1PE10.3," dt_adv=",1PE10.3,&
                &" dt=",1PE10.3)') dtheta_max, dt_adv, dtnew(ilevel)
        end if
     else
        ! Wave levels: existing Schrodinger CFL
        if(fdm_hybrid)then
           call fdm_kdb_max_level(ilevel, k2_dB)
           k2_eff = max(1.0d-30, min(k2_dB, k2_nyq))
        else
           k2_eff = k2_nyq
        end if
        dt_acc = fdm_courant / (hbar_code * k2_eff)
        dt_nyq = fdm_courant / (hbar_code * k2_nyq)
        if(ilevel==levelmin)then
           dtnew(ilevel)=MIN(dtnew(ilevel), dt_acc)
        else
           if(fdm_kinetic==1)then
              if(fdm_hybrid) dtnew(ilevel)=MIN(dtnew(ilevel), dt_acc)
           else
              dtnew(ilevel)=MIN(dtnew(ilevel), dt_nyq)
           end if
        end if
     end if
  end if

#ifdef ATON
  ! Maximum time step for ATON
  if(aton)then
     dt_aton = aton_time_step()
     if(dt_aton>0d0)then
        dtnew(ilevel)=MIN(dtnew(ilevel),dt_aton)
     end if
  end if
#endif

#ifdef RT
  ! Maximum time step for radiative transfer
  if(rt_advect)then
     call get_rt_courant_coarse(dt_rt)
     dtnew(ilevel) = 0.99999 * &
          MIN(dtnew(ilevel), dt_rt/2.0**(ilevel-levelmin) * rt_nsubcycle)
     if(static) RETURN
  endif
#endif

  if(pic) then

     dt_all=dtnew(ilevel); dt_loc=dt_all
     ekin_all=0.0; ekin_loc=0.0
     
!jhshin1
#ifdef _OPENMP
     ! Compute maximum time step on active region
     if(numbl(myid,ilevel)>0)then
        call pthreadLinkedList(headl(myid,ilevel),numbl(myid,ilevel),nthreads,nparticles,ptrhead,next)
        iekin_loc = 0
        idt_loc = dt_all
!$omp parallel private(subnump,igrid,jdt_loc, jekin_loc) reduction(+:iekin_loc), reduction(MIN: idt_loc)
        subnump = nparticles(mythread)
        igrid = ptrhead(mythread)
	    call sub_newdt_fine(ilevel, igrid,subnump, jdt_loc, jekin_loc, dtnew(ilevel))
        iekin_loc = iekin_loc + jekin_loc
        idt_loc = MIN(idt_loc, jdt_loc)
!$omp end parallel
        ekin_loc = iekin_loc
        dt_loc = idt_loc
     end if
#else 
     ! Compute maximum time step on active region
     if(numbl(myid,ilevel)>0)then
        ! Loop over grids
        ip=0
        igrid=headl(myid,ilevel)
        do jgrid=1,numbl(myid,ilevel)
           npart1=numbp(igrid)   ! Number of particles in the grid
           if(npart1>0)then
              ! Loop over particles
              ipart=headp(igrid)
              do jpart=1,npart1
                 ip=ip+1
                 ind_part(ip)=ipart
                 if(ip==nvector)then
                    call newdt2(ind_part,dt_loc,ekin_loc,ip,ilevel)
                    ip=0
                 end if
                 ipart=nextp(ipart)    ! Go to next particle
              end do
              ! End loop over particles
           end if
           igrid=next(igrid)   ! Go to next grid
        end do
        ! End loop over grids
        if(ip>0)call newdt2(ind_part,dt_loc,ekin_loc,ip,ilevel)
     end if
#endif
!jhshin2

     ! Minimize time step over all cpus
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(dt_loc,dt_all,1,MPI_DOUBLE_PRECISION,MPI_MIN,&
          & MPI_COMM_WORLD,info)
     call MPI_ALLREDUCE(ekin_loc,ekin_all,1,MPI_DOUBLE_PRECISION,MPI_SUM,&
          & MPI_COMM_WORLD,info)
#endif
#ifdef WITHOUTMPI
     dt_all=dt_loc
     ekin_all=ekin_loc
#endif
     ekin_tot=ekin_tot+ekin_all
     dtnew(ilevel)=MIN(dtnew(ilevel),dt_all)
     if(myid==1 .and. nstep_coarse_old < 36 .and. ilevel==levelmin &
        .and. fdm_use_hjm) then
        write(*,'(" HJM_CFL[pic]: dt_all=",1PE12.5," dt=",1PE12.5)') &
             dt_all, dtnew(ilevel)
     end if

  end if
!jhshin1
#ifdef _OPENMP
  deallocate(ptrhead, nparticles)
#endif
!jhshin2

  if(hydro)call courant_fine(ilevel)
  if(use_adm .and. adm_hpm) call adm_hpm_timestep(ilevel)
  if(myid==1 .and. nstep_coarse_old < 36 .and. ilevel==levelmin &
     .and. fdm_use_hjm) then
     write(*,'(" HJM_CFL[hydro]: dt=",1PE12.5)') dtnew(ilevel)
  end if

  ! SIDM timestep constraint: keep P_scatter < sidm_courant
  ! SIDM_DT_DIAGNOSTIC_BEGIN
  if(sidm .and. sidm_estimator_diagnostics) sidm_dt_before=dtnew(ilevel)
  ! The guard records a physical rate over the entire preceding interval;
  ! its per-substep Pmax must never be treated as a whole-step probability.
  if(sidm .and. sidm_probability_guard .and. sidm_rate_bound(ilevel)>0.0d0) then
     call units(sidm_scale_l,sidm_scale_t,sidm_scale_d,sidm_scale_v, &
          & sidm_scale_nH,sidm_scale_T2)
     call sidm_probability_timestep(sidm_rate_bound(ilevel),sidm_scale_t, &
          & sidm_courant,sidm_dt_rate,sidm_dt_invalid)
     if(sidm_dt_invalid/=0) &
          call sidm_probability_guard_abort('invalid probability timestep bound')
     dtnew(ilevel)=min(dtnew(ilevel),sidm_dt_rate)
  end if
  ! [SIDM] Per-cell collision subcycling bounds P inside sidm_scatter.
  if(sidm .and. .not.sidm_probability_guard .and. .not.sidm_cell_subcycle .and. &
       sidm_Pmax(ilevel) > 0.0d0) then
     dtnew(ilevel) = MIN(dtnew(ilevel), &
          sidm_courant / sidm_Pmax(ilevel) * dtold(ilevel))
  end if
  ! Optional local-limiter telemetry; preserve the physical expression above.
  ! Parent/subcycle limits are applied later by amr_step and logged separately.
  if(sidm .and. sidm_estimator_diagnostics .and. myid==1)then
     sidm_dt_candidate=0.0d0 ! inactive bound, not a physical zero timestep
     if(sidm_Pmax(ilevel)>0.0d0) &
          sidm_dt_candidate=sidm_courant/sidm_Pmax(ilevel)*dtold(ilevel)
     write(*,'(A,I0,A,I0,A,I0,7(A,ES22.14E3),A,L1,A,L1)') &
          ' SIDM_DT: coarse=',nstep_coarse,' fine=',nstep,' level=',ilevel, &
          ' a=',aexp,' dt_other=',sidm_dt_before,' dt_old=',dtold(ilevel), &
          ' pmax=',sidm_Pmax(ilevel),' courant=',sidm_courant,' dt_sidm=',sidm_dt_candidate, &
          ' dt_local=',dtnew(ilevel),' bound_active=',sidm_Pmax(ilevel)>0.0d0, &
          ' sidm_limited=',dtnew(ilevel)<sidm_dt_before
  end if
  ! SIDM_DT_DIAGNOSTIC_END

  ! SGS dt diagnostic: print per-level dt for first 20 coarse steps
  if(myid==1 .and. nstep_coarse_old < 80) then
     write(*,'(" SGS_DT: level=",I2," dt=",1PE10.3)') ilevel, dtnew(ilevel)
  end if

  ! HJM CFL debug: print breakdown for first 5 steps at levelmin
  if(myid==1 .and. nstep_coarse_old < 36 .and. ilevel==levelmin &
     .and. fdm_use_hjm) then
     write(*,'(" HJM_CFL_DBG: dtold=",1PE10.3," dt_final=",1PE10.3)') &
          dtold(ilevel), dtnew(ilevel)
  end if

#ifdef _OPENMP
111 format('  +Entering newdt_fine for level ',I2)
#else
111 format('   Entering newdt_fine for level ',I2)
#endif

end subroutine newdt_fine
!#####################################################################
!#####################################################################
subroutine sub_newdt_fine(ilevel, igrid, subnump, dt_loc, ekin_loc,dt_all)
  use pm_commons
  use amr_commons
  use hydro_commons
  use poisson_commons, ONLY: gravity_type
#ifdef RT
  use rt_parameters, ONLY: rt_advect, rt_nsubcycle
#endif
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel
  !-----------------------------------------------------------
  ! This routine compute the time step using 3 constraints:
  ! 1- a Courant-type condition using particle velocity
  ! 2- the gravity free-fall time
  ! 3- configurable maximum fractional variation for aexp
  ! 4- maximum step time for ATON
  ! This routine also compute the particle kinetic energy.
  !-----------------------------------------------------------
  integer::igrid,jgrid,ipart,jpart,nx_loc
  integer::npart1,ip,info,ilev
  integer,dimension(1:nvector)::ind_part
  integer subnump

  real(kind=8)::dt_loc,dt_all,ekin_loc,ekin_all,dt_acc_min
  real(kind=8)::idt_loc,iekin_loc
  real(dp)::tff,fourpi,threepi2
  real(dp)::aton_time_step,dt_aton,dt_rt
  real(dp)::dx_min,dx,scale,dt_fact,limiting_dt_fact
  logical::highest_level
  ip=0
  dt_loc = dt_all
  ekin_loc = 0
  do jgrid=1,subnump
     npart1=numbp(igrid)   ! Number of particles in the grid
     if(npart1>0)then
        ! Loop over particles
        ipart=headp(igrid)
        do jpart=1,npart1
           ip=ip+1
           ind_part(ip)=ipart
           if(ip==nvector)then
              call newdt2(ind_part,dt_loc,ekin_loc,ip,ilevel)
              ip=0
           end if
           ipart=nextp(ipart)    ! Go to next particle
        end do
        ! End loop over particles
     end if
     igrid=next(igrid)   ! Go to next grid
  end do
  ! End loop over grids
  if(ip>0) then
     call newdt2(ind_part,dt_loc,ekin_loc,ip,ilevel)
  endif

end subroutine sub_newdt_fine
!#####################################################################
!#####################################################################
!#####################################################################
!#####################################################################
subroutine newdt2(ind_part,dt_loc,ekin_loc,nn,ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
  implicit none
  real(kind=8)::dt_loc,ekin_loc
  integer::nn,ilevel
  integer,dimension(1:nvector)::ind_part

  integer::i,idim,nx_loc
  real(dp)::dx,dx_loc,scale,dtpart
  real(dp),dimension(1:nvector)::v2

  ! Compute time step
  dx=0.5D0**ilevel
  nx_loc=(icoarse_max-icoarse_min+1)
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale

  v2(1:nn)=0.0D0
  do idim=1,ndim
     do i=1,nn
        v2(i)=MAX(v2(i),vp(ind_part(i),idim)**2)
!        v2(i)=v2(i)+vp(ind_part(i),idim)**2
     end do
  end do
  do i=1,nn
     if(v2(i)>0.0D0)then
        dtpart=courant_factor*dx_loc/sqrt(v2(i))
        dt_loc=MIN(dt_loc,dtpart)
     end if
  end do

  ! Compute kinetic energy
  do idim=1,ndim
     do i=1,nn
        ekin_loc=ekin_loc+0.5D0*mp(ind_part(i))*vp(ind_part(i),idim)**2
     end do
  end do
    
end subroutine newdt2

