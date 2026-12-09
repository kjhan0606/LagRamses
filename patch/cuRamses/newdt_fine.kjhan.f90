subroutine newdt_fine(ilevel)
  use pm_commons
  use amr_commons
  use hydro_commons
  use poisson_commons, ONLY: gravity_type
  use fdm_commons, ONLY: hbar_code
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
#ifndef _OPENMP
  integer,dimension(1:nvector),save::ind_part
#else
  integer, dimension(:), allocatable:: nparticles, ptrhead
  integer mythread, nthreads,nwork,icount,jcount,npart3,subnump
  common /openmpthreads/ mythread, nthreads
!$omp threadprivate(/openmpthreads/)
#endif

  real(kind=8)::dt_loc,dt_all,ekin_loc,ekin_all,dt_acc_min
  real(kind=8)::idt_loc,iekin_loc
  real(kind=8)::jdt_loc,jekin_loc
  real(dp)::tff,fourpi,threepi2
  real(dp)::aton_time_step,dt_aton,dt_rt
  real(dp)::dx_min,dx,scale,dt_fact,limiting_dt_fact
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
  ! FDM kinetic CFL: dt < fdm_courant * dx^2 * a^2 / (6 * hbar_code)
  if(use_fdm .and. hbar_code > 0.0d0)then
     dtnew(ilevel)=MIN(dtnew(ilevel), &
          fdm_courant * (0.5d0**ilevel*boxlen/dble(icoarse_max-icoarse_min+1))**2 &
          * aexp**2 / (6.0d0 * hbar_code))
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

  end if
!jhshin1
#ifdef _OPENMP
  deallocate(ptrhead, nparticles)
#endif
!jhshin2

  if(hydro)call courant_fine(ilevel)
  if(use_adm .and. adm_hpm) call adm_hpm_timestep(ilevel)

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


