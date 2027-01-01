! Native periodic gravity publication and common-time evolution.
! Stellar and physical-sink endpoint transactions are separately enabled.
module qumond_composite_runtime
  use amr_commons
  use poisson_commons
  use qumond_composite, only: composite_solve_qumond
  use qumond_native_partition, only: build_qumond_native_partition
  use qumond_composite_clouds, only: protect_cloud_parents
  use qumond_composite_particles
  use qumond_composite_sinks
  use pm_commons, only: nsink,vsink,idsink,msink,xsink,nindsink,agn_pending_erg,agn_mechanical_pending,dMsmbh,Esave
  use pm_commons, only: dMBH_coarse,dMEd_coarse
  use pm_parameters, only: npart
  use hydro_commons, only: uold,unew,smallr,nvar,courant_factor
#ifdef PHASE0_STELLAR_ENRICHMENT
  use stellar_enrichment_config, only: use_channel_resolved_feedback
#endif
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
  private
  public :: qumond_publish_fixed_source,qumond_restore_published
  public :: qumond_fixed_epoch_fields,qumond_check_checkpoint
  public :: qumond_evolution_begin,qumond_evolution_end
  public :: qumond_stellar_endpoint,qumond_regrid_endpoint
  real(dp),allocatable :: saved_phi(:),saved_force(:,:),saved_rho(:)
  real(dp),allocatable :: saved_gas(:)
  ! Solver scratch only. Neither array may enter the physical time history.
  ! Cell-indexed guesses during remapping, then one leaf-ordered increment.
  real(dp),allocatable :: regrid_guess(:,:),remapped_delta(:,:)
  real(dp) :: remap_time=0d0,remap_dt=0d0
  real(dp),allocatable :: earlier_delta(:,:)
  real(dp) :: delta_end(2)=0d0,delta_dt(2)=0d0
  public :: qumond_guess_difference
  type(composite_exchange_t),target :: distributed_exchange
  type(composite_exchange_t),pointer :: partition=>null()
  real(dp) :: saved_time=-huge(1d0),physical_rho_max=0d0,evolution_start=0d0,evolution_dt=0d0
  real(dp) :: published_aexp=0d0,proper_start=0d0
  logical :: evolution_open=.false.
  integer :: export_count=0,evolution_epoch=-1
  integer :: published_epoch=-1
  integer :: source_generation=0,published_generation=-1
  logical :: published_gas_on_fixed_mesh=.false.
  integer(i8b) :: published_leaves=0_i8b
  real(dp) :: published_residual(2)=0d0,published_balance=0d0,published_mean_phi=0d0,published_force_norm=0d0
contains
  ! Solve the instantaneous periodic fields in private arrays. The caller owns
  ! the source epoch and mesh. No time histories or hierarchy fields are published here.
  subroutine qumond_fixed_epoch_fields(mesh,density,pn,pq,have_q_guess,phantom, &
       fourpi,a0,external,iterations,residual,balance,exchange)
    use dark_energy_commons, only: cosmo_poisson_fourpi
    type(composite_mesh_t),intent(in) :: mesh
    real(dp),intent(in) :: density(:)
    real(dp),intent(inout) :: pn(:),pq(:)
    logical,intent(in) :: have_q_guess
    real(dp),intent(out) :: phantom(:),fourpi,a0,external(3),residual(2),balance
    integer,intent(out) :: iterations(2)
    type(composite_exchange_t),optional,intent(in) :: exchange
    real(dp),allocatable :: rhs(:)
    real(dp) :: volume,scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2
    integer :: ierr,env_status
    logical :: fft_base
    character(len=8) :: flag
    character(len=80) :: failure

    call get_environment_variable('RAR_QUMOND_FFT_PRECOND',flag,status=env_status)
    if(env_status==1)flag='0'
    if(env_status/=0.and.env_status/=1)call fail('cannot read RAR_QUMOND_FFT_PRECOND')
    if(flag/='0'.and.flag/='1')call fail('RAR_QUMOND_FFT_PRECOND must be 0 or 1')
    fft_base=flag=='1'
    fourpi=cosmo_poisson_fourpi(aexp,1d0)
    if(.not.ieee_is_finite(fourpi).or.fourpi<=0d0)call fail('invalid Poisson coefficient')
    volume=composite_global_sum(exchange,sum(mesh%volume))
    allocate(rhs(mesh%n))
    ! Centre the source before summing. Subtracting the mean of the
    ! full density can leave a constant larger than a near-uniform
    ! perturbation. A single global offset preserves inter-rank contrasts.
    block
      real(dp) :: reference_density
      reference_density=composite_global_extreme(exchange,minval(density),minimum=.true.)
      rhs=density-reference_density
      rhs=fourpi*(rhs-composite_global_sum(exchange,sum(rhs*mesh%volume))/volume)
      rhs=rhs-composite_global_sum(exchange,sum(rhs*mesh%volume))/volume
    end block
    if(use_mond)then
       call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
       a0=a0_mond*scale_t**2/scale_l
       external=g_ext_mond*scale_t**2/scale_l
       call composite_solve_qumond(mesh,rhs,volume,pn,pq,have_q_guess,phantom, &
            fourpi,a0,external,iterations,residual,balance,failure,fft_base,exchange)
       if(len_trim(failure)>0)call fail(failure)
    else
       call composite_solve(mesh,rhs,pn,1d-9,1200,40,iterations(1),residual(1),ierr,fft_base,exchange)
       if(ierr==5)call fail('FFT preconditioner unavailable or invalid base geometry')
       if(ierr/=0)call fail('Newtonian solve did not converge')
       a0=0d0;external=0d0;phantom=0d0;balance=0d0
       pq=pn;iterations(2)=0;residual(2)=residual(1)
    endif
    if(fft_base.and.iterations(1)>0.and.(myid==1.or..not.present(exchange))) &
         write(*,*) 'RAR_QUMOND_FFT_PRECOND_V1',mesh%n,iterations(1)
  end subroutine qumond_fixed_epoch_fields

  ! Resolve once on the MPI thread before even an empty roster can publish.
  subroutine configure_clouds()
    use pm_parameters, only: nstar_tot
#ifndef WITHOUTMPI
    use mpi_mod
#endif
    implicit none
    integer :: status,ios,unit,mode,step,ranks,info
    real(dp) :: values(3),lo(3),hi(3),epoch,clock
    character(128) :: flag,digest
    logical :: allow
    call get_environment_variable('RAR_QUMOND_LEGACY_EMPTY_CLOUD',flag,status=status)
    allow=status==0.and.flag=='1'
    if(status/=1.and..not.(status==0.and.(flag=='0'.or.allow)))call reject('invalid legacy opt-in')
    call parse_width('RAR_NATIVE_PARTICLE_CLOUD_WIDTH',1)
    if(qh_sink_sources)call parse_width('RAR_NATIVE_SINK_CLOUD_WIDTH',2)
    values=[qh_cloud_width,merge(1d0,0d0,allow)]
    lo=values;hi=values
#ifndef WITHOUTMPI
    if(ncpu>1)then
       call MPI_Allreduce(values,lo,3,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,info)
       if(info/=MPI_SUCCESS)call reject('MPI minimum')
       call MPI_Allreduce(values,hi,3,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,info)
       if(info/=MPI_SUCCESS)call reject('MPI maximum')
    endif
#endif
    if(any(lo/=hi))call reject('inconsistent rank settings')
    if(qh_checkpoint_restored.and..not.qh_cloud_recorded)then
       ! Absence of live bodies alone cannot authorize a silent width change.
       if(.not.allow)call reject('legacy checkpoint lacks cloud metadata')
       if(npart/=0.or.nstar_tot/=0.or.nsink/=0.or.nindsink/=0)call reject('legacy nonempty roster')
       if(qh_checkpoint_sources/=63.and.qh_checkpoint_sources/=127)call reject('legacy source mode')
       ! The launcher verifies SHA256 against the immutable run manifests.
       open(newunit=unit,file='verified_empty_cloud.txt',status='old',action='read',iostat=ios)
       if(ios/=0)call reject('missing legacy receipt')
       mode=-1;step=-1;ranks=-1;epoch=-1;clock=huge(1d0);digest=''
       read(unit,*,iostat=ios)mode,step,ranks,epoch,clock,qh_cloud_saved,digest
       close(unit)
       if(ios/=0.or.mode/=qh_checkpoint_sources.or.step/=nstep_coarse.or.ranks/=ncpu.or. &
            epoch/=aexp.or.clock/=t.or.len_trim(digest)/=64.or.verify(trim(digest),'0123456789abcdef')/=0) &
            call reject('legacy receipt mismatch')
       if(myid==1)write(*,*)'RAR_QUMOND_LEGACY_EMPTY_V1 ',trim(digest)
    else if(allow)then
       call reject('legacy opt-in without legacy checkpoint')
    endif
    if(qh_checkpoint_restored)then
       if(any(.not.ieee_is_finite(qh_cloud_saved)).or.any(qh_cloud_saved/=qh_cloud_width)) &
            call reject('checkpoint width mismatch')
    endif
    qh_cloud_ready=.true.
    if(myid==1)write(*,'(A,2(1X,ES26.17E3))')'RAR_QUMOND_CLOUD_V1 CUBE_TOPHAT COMOVING_CODE',qh_cloud_width
  contains
    subroutine parse_width(name,k)
      character(*),intent(in)::name
      integer,intent(in)::k
      character(128)::text
      integer::rc
      qh_cloud_width(k)=boxlen*0.5d0**levelmin
      call get_environment_variable(name,text,status=rc)
      if(rc==1)return
      text=adjustl(text)
      if(rc/=0.or.len_trim(text)==0.or.verify(trim(text),'0123456789+-.dDeE')/=0)call reject('invalid '//name)
      read(text,*,iostat=rc)qh_cloud_width(k)
      if(rc/=0.or..not.ieee_is_finite(qh_cloud_width(k)).or.qh_cloud_width(k)<boxlen*0.5d0**nlevelmax &
           .or.qh_cloud_width(k)>boxlen)call reject('invalid '//name)
    end subroutine
    subroutine reject(reason)
      use iso_fortran_env, only: output_unit
      character(*),intent(in)::reason
      write(*,'(A,I0,1X,A)')'FATAL: QUMOND cloud CPU ',myid,trim(reason)
      flush(output_unit)
#ifndef WITHOUTMPI
      call MPI_Abort(MPI_COMM_WORLD,94,info)
#endif
      error stop 94
    end subroutine
  end subroutine configure_clouds

  ! For three equal intervals the second difference corrects the linear
  ! extrapolation exactly for a quadratic in time. On unequal intervals
  ! leave the ordinary secant guess alone. Keep the preceding difference
  ! even on a change of step so equal spacing can be recovered later.
  subroutine qumond_guess_difference(guess,current,previous,delta,finish,interval,now,last,older,used)
    real(dp),intent(inout) :: guess(:),delta(:),finish,interval
    real(dp),intent(in) :: current(:),previous(:),now,last,older
    logical,intent(out) :: used
    real(dp) :: h
    integer :: i
    h=last-older
    used=h>0d0.and.finish==older.and.interval==h.and.now-last==h
    do i=1,size(guess)
       if(used)guess(i)=guess(i)+((current(i)-previous(i))-delta(i))
       delta(i)=current(i)-previous(i)
    enddo
    finish=last
    interval=h
  end subroutine qumond_guess_difference

  subroutine build_runtime_mesh()
    integer::ierr
    if(allocated(remapped_delta))deallocate(remapped_delta)
    if(allocated(earlier_delta))deallocate(earlier_delta)
    delta_dt=0d0
    if(qh_mpi)then
       call build_qumond_native_partition(qh_composite_mesh,distributed_exchange,ierr)
       partition=>distributed_exchange
    else
       nullify(partition)
       call composite_native_build(qh_composite_mesh,ierr)
    endif
    if(ierr/=0)call fail('native geometry')
  end subroutine

  subroutine qumond_publish_fixed_source(regridded)
    logical,optional,intent(in)::regridded
    real(dp),allocatable :: density(:),pn(:),pq(:),phantom(:),gradient(:,:),draft_n(:)
    real(dp)::xx(nvector,3),dd(nvector),fourpi,a0,external(3),residual(2),balance,mean_phi,force_square
    real(dp)::guess_ratio(2),previous_interval,remap_ratio
    integer::i,j,k,lev,ids(nvector),ierr,iterations(2),cell,export_status,unit,guess_status,sample_stride
    integer(i8b)::leaves
    character(len=8)::export_env,guess_env
    logical :: reuse_force
    character(len=80)::leaf_file
    logical :: same_time_refresh,have_q_guess,export_new_faces,used(2),carry_gas_delta
    if(.not.qh_publish)call clean_stop
    if(pic.and..not.qh_cloud_ready)call configure_clouds()
    if(.not.allocated(qh_composite_mesh%cell))call build_runtime_mesh()
    if(nstep_coarse==0)call continuum_check()
    associate(mesh=>qh_composite_mesh)
    same_time_refresh=qh_evolve.and.saved_time==t.and.allocated(saved_gas).and. &
         source_generation/=published_generation
    if(same_time_refresh)then
       if(.not.qh_stellar_sources.or.evolution_open.or.source_generation/=published_generation+1) &
            call fail('unauthorized same-time physical source replacement')
    endif
    if(qh_evolve.and.saved_time==t.and.allocated(saved_gas).and..not.same_time_refresh)then
       if(any(uold(mesh%cell,1)/=saved_gas))call fail('completed endpoint gas source changed')
       if(pic)then
          if(.not.native_particles_cached())call fail('completed endpoint particle source changed')
       endif
       if(qh_sink_sources)then
          if(.not.native_sinks_cached())call fail('completed endpoint physical sink source changed')
       endif
       published_epoch=nstep_coarse
       qh_epoch(:,levelmin:nlevelmax)=nstep_coarse
       call qumond_restore_published()
       return
    endif
    if(qh_evolve)then
       if(.not.all(ieee_is_finite(uold(mesh%cell,:))).or.any(uold(mesh%cell,1)<smallr)) &
            call fail('invalid raw evolving gas before density floor')
       if(any(uold(mesh%cell,5)-0.5d0*sum(uold(mesh%cell,2:4)**2,dim=2)/uold(mesh%cell,1)<=0d0)) &
            call fail('nonpositive raw evolving gas internal energy')
    endif
    if(same_time_refresh)then
       ! No particle, sink, mesh or gas-density change can contribute to a
       ! distinct Poisson problem at this already converged epoch.
       reuse_force=qumond_pic_switch('RAR_QUMOND_REUSE_UNCHANGED_GAS').and. &
            use_mond.and.gravity_type==0.and.published_gas_on_fixed_mesh.and.npart==0.and.nsink==0.and. &
            published_epoch==nstep_coarse.and.(.not.cosmo.or.published_aexp==aexp)
       if(reuse_force)reuse_force=all(uold(mesh%cell,1)==saved_gas).and.all(qh_valid(:,levelmin:nlevelmax))
       if(reuse_force.and.pic)reuse_force=native_particles_cached()
       if(reuse_force.and.qh_sink_sources)reuse_force=native_sinks_cached()
       if(reuse_force)then
          ! Keep diagnostic samples and field exports on the normal solve path.
          call get_environment_variable('RAR_QUMOND_GUESS_SAMPLE',export_env,status=export_status)
          reuse_force=export_status/=0.or.trim(export_env)/='1'
          call get_environment_variable('RAR_QUMOND_COMPOSITE_EXPORT',export_env,status=export_status)
          reuse_force=reuse_force.and.(export_status/=0.or.trim(export_env)/='1')
       endif
       if(composite_global_sum(partition,merge(1d0,0d0,reuse_force))==real(ncpu,dp))then
          published_generation=source_generation
          call qumond_restore_published()
          if(myid==1)then
             do lev=levelmin,nlevelmax
                do k=1,2
                   write(*,*) 'RAR_QUMOND_HISTORY_V1',k,lev,t,qh_old_time(k,lev),.false.
                enddo
             enddo
             write(*,*) 'RAR_QUMOND_GAS_FIELD_REUSE_V1',nstep_coarse,t,source_generation
          endif
          call report_publication([0,0],same_time_refresh)
          return
       endif
    endif
    allocate(density(mesh%n),pn(mesh%n),pq(mesh%n),phantom(mesh%n),gradient(3,mesh%n))
    if(cosmo)then
       density=uold(mesh%cell,1)
       if(any(density<0d0))call fail('negative prescribed cosmological gas density')
    else
       density=max(uold(mesh%cell,1),smallr)
    endif
    if(gravity_type<0)then
       do lev=levelmin,nlevelmax
          k=0
          do i=1,mesh%n
             if(mesh%level(i)/=lev)cycle
             k=k+1;ids(k)=i;xx(k,:)=mesh%center(:,i)
             if(k==nvector)then
                call add_analytic(k,boxlen*0.5d0**lev);k=0
             endif
          enddo
          if(k>0)call add_analytic(k,boxlen*0.5d0**lev)
       enddo
    endif
    if(pic)call native_particles_source(mesh,density,use_mond)
    if(qh_sink_sources)call native_sinks_source(mesh,density)
    if(.not.all(ieee_is_finite(density)))call fail('source is nonfinite')
    physical_rho_max=composite_global_extreme(partition,maxval(abs(density)),minimum=.false.)
    pn=0d0
    if(all(qh_valid(1,levelmin:nlevelmax)))pn=qh_current(mesh%cell,1)
    have_q_guess=all(qh_valid(2,levelmin:nlevelmax))
    if(have_q_guess)pq=qh_current(mesh%cell,2)
    ! A secant predictor changes only the Krylov initial vector. The native
    ! face operator and the independently computed residual remain identical.
    call get_environment_variable('RAR_QUMOND_SECANT_GUESS',guess_env,status=guess_status)
    if(guess_status==1)guess_env='0'
    if(guess_status/=0.and.guess_status/=1)call fail('cannot read QUMOND secant predictor setting')
    if(guess_env/='0'.and.guess_env/='1'.and.guess_env/='2')call fail('RAR_QUMOND_SECANT_GUESS must be 0, 1 or 2')
    guess_ratio=0d0
    if(guess_env/='0'.and.qh_evolve.and..not.same_time_refresh)then
       do k=1,2
          if(.not.all(qh_valid(k,levelmin:nlevelmax)))cycle
          if(any(qh_time(k,levelmin:nlevelmax)/=qh_time(k,levelmin)))cycle
          if(any(qh_old_time(k,levelmin:nlevelmax)/=qh_old_time(k,levelmin)))cycle
          previous_interval=qh_time(k,levelmin)-qh_old_time(k,levelmin)
          if(previous_interval<=0d0.or.t<=qh_time(k,levelmin))cycle
          if(t-qh_time(k,levelmin)>2d0*previous_interval)cycle
          guess_ratio(k)=(t-qh_time(k,levelmin))/previous_interval
       enddo
       if(guess_ratio(1)>0d0)pn=pn+guess_ratio(1)*(pn-qh_previous(mesh%cell,1))
       if(guess_ratio(2)>0d0)pq=pq+guess_ratio(2)*(pq-qh_previous(mesh%cell,2))
       ! Same-time source replacement changes the latest solution only.
       ! Advance the scratch history once per distinct time on this mesh.
       if(guess_env=='2')then
          if(.not.allocated(earlier_delta))allocate(earlier_delta(mesh%n,2))
          used=.false.
          do k=1,2
             if(guess_ratio(k)<=0d0)then
                delta_dt(k)=0d0
                cycle
             endif
             if(k==1)then
                call qumond_guess_difference(pn,qh_current(mesh%cell,k),qh_previous(mesh%cell,k), &
                     earlier_delta(:,k),delta_end(k),delta_dt(k),t,qh_time(k,levelmin),qh_old_time(k,levelmin),used(k))
             else
                call qumond_guess_difference(pq,qh_current(mesh%cell,k),qh_previous(mesh%cell,k), &
                     earlier_delta(:,k),delta_end(k),delta_dt(k),t,qh_time(k,levelmin),qh_old_time(k,levelmin),used(k))
             endif
          enddo
          if(myid==1)write(*,'(A,I0,2(1X,I0))') 'RAR_QUMOND_QUADRATIC_GUESS_V1 ',nstep_coarse,merge(1,0,used)
       endif
       if(myid==1)write(*,'(A,I0,3(1X,ES24.16E3))') 'RAR_QUMOND_SECANT_GUESS_V1 ',nstep_coarse,t,guess_ratio
    endif
    ! Rebuilding a mesh resets both published times to the common endpoint.
    ! Try the old time difference only once, on the next distinct solve.
    ! A stellar endpoint advances the generation even before any stars exist.
    ! Preserve only solver scratch across a refresh with unchanged gas and
    ! no particle or sink sources. All ranks must agree before the next solve.
    if(allocated(remapped_delta))then
       carry_gas_delta=.false.
       if(same_time_refresh)then
          carry_gas_delta=qumond_pic_switch('RAR_QUMOND_REGRID_GAS_HISTORY').and. &
               gravity_type==0.and.t==remap_time.and.npart==0.and.nsink==0
          if(carry_gas_delta)carry_gas_delta=all(density==saved_gas)
          carry_gas_delta=composite_global_sum(partition,merge(1d0,0d0,carry_gas_delta))==real(ncpu,dp)
          if(carry_gas_delta.and.myid==1)write(*,*) 'RAR_QUMOND_REGRID_GAS_HISTORY_V1',nstep_coarse,t
       endif
       if(guess_env/='0'.and.qh_evolve.and..not.same_time_refresh.and.t>remap_time.and. &
            t-remap_time<=2d0*remap_dt.and.all(guess_ratio==0d0).and. &
            all(qh_valid(:,levelmin:nlevelmax)).and.all(qh_time(:,levelmin:nlevelmax)==remap_time).and. &
            all(qh_old_time(:,levelmin:nlevelmax)==remap_time))then
          if(size(remapped_delta,1)/=mesh%n)call fail('stale regrid increment')
          remap_ratio=(t-remap_time)/remap_dt
          pn=pn+remap_ratio*remapped_delta(:,1)
          pq=pq+remap_ratio*remapped_delta(:,2)
          if(.not.all(ieee_is_finite(pn)).or..not.all(ieee_is_finite(pq)))call fail('nonfinite regrid secant')
          if(myid==1)write(*,'(A,I0,3(1X,ES24.16E3))') 'RAR_QUMOND_REGRID_SECANT_V1 ', &
               nstep_coarse,t,remap_time,remap_ratio
       endif
       if(.not.carry_gas_delta)deallocate(remapped_delta)
    endif
    if(allocated(regrid_guess))then
       if(.not.present(regridded))call fail('unexpected regrid guess')
       if(.not.regridded.or.any(qh_valid(:,levelmin:nlevelmax)))call fail('regrid guess outside fresh mesh')
       pn=regrid_guess(mesh%cell,1);pq=regrid_guess(mesh%cell,2)
       if(size(regrid_guess,2)==4)then
          if(guess_env=='0')call fail('regrid secant requires a secant predictor')
          allocate(remapped_delta(mesh%n,2))
          remapped_delta=regrid_guess(mesh%cell,3:4)
       endif
       deallocate(regrid_guess)
       if(.not.all(ieee_is_finite(pn)).or..not.all(ieee_is_finite(pq)))call fail('nonfinite regrid guess')
       have_q_guess=.true.
       if(myid==1)write(*,*) 'RAR_QUMOND_REGRID_GUESS_V1',nstep_coarse,t
    endif
    call qumond_fixed_epoch_fields(mesh,density,pn,pq,have_q_guess,phantom, &
         fourpi,a0,external,iterations,residual,balance,partition)
    call composite_slopes(mesh,pq,gradient,ierr,partition)
    if(ierr/=0)call fail('force reconstruction')
    if(.not.allocated(saved_phi))then
       allocate(saved_phi(size(phi)),saved_force(size(phi),3),saved_rho(size(phi)))
    endif
    allocate(draft_n(size(phi)))
    saved_phi=0d0;saved_force=0d0;saved_rho=0d0;draft_n=0d0
    do i=1,mesh%n
       cell=mesh%cell(i)
       draft_n(cell)=pn(i);saved_phi(cell)=pq(i)
       saved_force(cell,:)=-gradient(:,i);saved_rho(cell)=density(i)+phantom(i)
    enddo
    do lev=nlevelmax,1,-1
       if(lev<nlevelmax)then
          do j=1,active(lev)%ngrid
             do k=1,twotondim
                cell=ICELL_OF(active(lev)%igrid(j),k)
                if(son(cell)>0)call restrict_cell(cell)
             enddo
          enddo
       endif
       ! A refined parent can own a virtual child oct. Exchange the
       ! completed child level before restricting onto the next parent level.
       if(qh_mpi.and.numbtot(1,lev)>0)then
          call make_virtual_fine_dp(draft_n(1),lev)
          call make_virtual_fine_dp(saved_phi(1),lev)
          call make_virtual_fine_dp(saved_rho(1),lev)
          do k=1,3
             call make_virtual_fine_dp(saved_force(1,k),lev)
          enddo
       endif
    enddo
    do cell=1,ncoarse
       if(son(cell)>0)call restrict_cell(cell)
    enddo
    if(.not.all(ieee_is_finite(saved_phi)).or..not.all(ieee_is_finite(saved_force)).or. &
         .not.all(ieee_is_finite(saved_rho)))call fail('nonfinite draft fields')
    ! Publish a complete hierarchy only after both stages converge. Particle
    ! gathers use the same fixed-cloud weights as the physical source deposit.
    if(pic)call native_particles_force(mesh,saved_force)
    if(qh_sink_sources)call native_sinks_force(mesh,saved_force)
    do lev=levelmin,nlevelmax
       do i=1,size(phi)
          if(qh_cell_level(i)/=lev)cycle
          if(qh_valid(1,lev))then
             if(.not.same_time_refresh)qh_previous(i,1)=qh_current(i,1)
          else
             qh_previous(i,1)=draft_n(i)
          endif
          if(qh_valid(2,lev))then
             if(.not.same_time_refresh)qh_previous(i,2)=qh_current(i,2)
          else
             qh_previous(i,2)=saved_phi(i)
          endif
          qh_current(i,1)=draft_n(i);qh_current(i,2)=saved_phi(i)
          phi_old(i)=qh_previous(i,2)
       enddo
       do k=1,2
          if(qh_valid(k,lev))then
             if(.not.same_time_refresh)qh_old_time(k,lev)=qh_time(k,lev)
          else
             qh_old_time(k,lev)=t
          endif
          if(myid==1)write(*,*) 'RAR_QUMOND_HISTORY_V1',k,lev,t,qh_old_time(k,lev),.not.qh_valid(k,lev)
          qh_time(k,lev)=t;qh_valid(k,lev)=.true.;qh_epoch(k,lev)=nstep_coarse
       enddo
    enddo
    published_epoch=nstep_coarse
    published_generation=source_generation
    ! Reuse only a field solved at a distinct time on the same mesh.
    ! A regrid or a fresh same-time solve can manage scratch predictors.
    published_gas_on_fixed_mesh=.not.same_time_refresh.and.npart==0.and.nsink==0
    if(present(regridded))then
       if(regridded)published_gas_on_fixed_mesh=.false.
    endif
    if(cosmo)published_aexp=aexp
    saved_time=t
    if(qh_evolve)then
       if(.not.allocated(saved_gas))allocate(saved_gas(mesh%n))
       saved_gas=uold(mesh%cell,1)
    endif
    call qumond_restore_published()
    leaves=global_leaves()
    mean_phi=composite_global_sum(partition,sum(saved_phi(mesh%cell)*mesh%volume))
    force_square=composite_global_sum(partition,sum(mesh%volume*sum(gradient**2,dim=1)))
    published_leaves=leaves
    published_residual=residual
    published_balance=balance
    published_mean_phi=mean_phi
    published_force_norm=sqrt(force_square)
    call report_publication(iterations,same_time_refresh)
    ! Bounded, deterministic field sample for paired initial-guess comparisons.
    call get_environment_variable('RAR_QUMOND_GUESS_SAMPLE',export_env,status=export_status)
    if(export_status==0.and.trim(export_env)=='1')then
       sample_stride=max(1,(mesh%n+255)/256)
       do i=1,mesh%n,sample_stride
          write(*,'(A,2(1X,I0),1X,ES24.16E3,1X,I0,9(1X,ES24.16E3))') &
               'RAR_QUMOND_GUESS_SAMPLE_V1',nstep_coarse,source_generation,t,mesh%level(i), &
               mesh%center(:,i),density(i),pn(i),pq(i),-gradient(:,i)
       enddo
    endif
    export_env=''
    call get_environment_variable('RAR_QUMOND_COMPOSITE_EXPORT',export_env,status=export_status)
    if(export_status==0.and.trim(export_env)=='1'.and.(nstep_coarse==0.or.qh_evolve))then
       leaf_file='composite_leaf_state.tsv'
       if(qh_evolve)write(leaf_file,'("composite_epoch_",I5.5,"_leaf.tsv")')export_count
       if(qh_mpi)write(leaf_file,'("composite_epoch_",I5.5,"_rank",I5.5,"_leaf.tsv")')export_count,myid
       open(newunit=unit,file=trim(leaf_file),status='new',action='write',iostat=ierr)
       if(ierr/=0)call fail('leaf export exists or cannot be created')
       write(unit,'(A,5(1X,ES24.16))') '# constants',fourpi,a0,external
       if(cosmo)write(unit,'(A,1X,ES24.16)') '# source_aexp',published_aexp
       if(qh_evolve)write(unit,'(A,1X,I0,1X,ES24.16)') '# epoch',nstep_coarse,t
       do i=1,mesh%n
          write(unit,'(2(I0,1X),11(ES24.16,1X))') mesh%cell(i),mesh%level(i),mesh%center(:,i), &
               mesh%width(i),density(i),pn(i),pq(i),phantom(i),-gradient(:,i)
       enddo
       close(unit)
       export_new_faces=.false.
       if(present(regridded))export_new_faces=regridded
       if((.not.qh_evolve.or.export_count==0.or.export_new_faces).and..not.qh_mpi)then
       leaf_file='composite_faces.tsv'
       if(export_new_faces)write(leaf_file,'("composite_epoch_",I5.5,"_faces.tsv")')export_count
       open(newunit=unit,file=trim(leaf_file),status='new',action='write',iostat=ierr)
       if(ierr/=0)call fail('face export exists or cannot be created')
       do i=1,mesh%nface
          write(unit,'(3(I0,1X),2(ES24.16,1X))') mesh%left(i),mesh%right(i),mesh%axis(i), &
               mesh%area(i),mesh%distance(i)
       enddo
       close(unit)
       endif
       if(pic)call native_particles_export(export_count)
       if(qh_sink_sources)call native_sinks_export(export_count)
       export_count=export_count+1
    endif
    end associate
  contains
    subroutine add_analytic(n,dx)
      integer,intent(in)::n
      real(dp),intent(in)::dx
      integer::q
      call rho_ana(xx,dd,dx,n)
      do q=1,n
         density(ids(q))=density(ids(q))+dd(q)
      enddo
    end subroutine
    subroutine restrict_cell(parent)
      integer,intent(in)::parent
      integer::c,child,grid
      grid=son(parent)
      draft_n(parent)=0d0;saved_phi(parent)=0d0;saved_force(parent,:)=0d0;saved_rho(parent)=0d0
      do c=1,twotondim
         child=ICELL_OF(grid,c)
         draft_n(parent)=draft_n(parent)+draft_n(child)/real(twotondim,dp)
         saved_phi(parent)=saved_phi(parent)+saved_phi(child)/real(twotondim,dp)
         saved_force(parent,:)=saved_force(parent,:)+saved_force(child,:)/real(twotondim,dp)
         saved_rho(parent)=saved_rho(parent)+saved_rho(child)/real(twotondim,dp)
      enddo
    end subroutine
  end subroutine qumond_publish_fixed_source

  subroutine report_publication(iterations,same_time_refresh)
    integer,intent(in) :: iterations(2)
    logical,intent(in) :: same_time_refresh
    if(myid==1)write(*,*) 'RAR_COMPOSITE_MODEL_V1',use_mond,gravity_type
    if(qh_stellar_sources)write(*,*) 'RAR_QUMOND_SOURCE_GENERATION_V1', &
         nstep_coarse,t,source_generation,same_time_refresh
    if(myid==1)write(*,*) 'RAR_QUMOND_PUBLICATION_V1',nstep_coarse,t,published_leaves,iterations, &
         published_residual,published_balance,published_mean_phi,published_force_norm
  end subroutine report_publication

  subroutine continuum_check()
    ! Smooth periodic continuum solution: phi_N=cos(k*x)/k, g_N=sin(k*x).
    ! A constant transverse external field keeps nu smooth at internal zeros.
    ! The internal QUMOND force is then (nu*sin(k*x),0,0), with zero mean.
    ! Sources come from the analytic Laplacian, not composite_apply(exact).
    real(dp),allocatable::exact(:),rhs(:),pn(:),pq(:),ph(:),grad(:,:),gx(:),fq(:)
    real(dp)::k,resn,resq,en,egn,egq,external(3),removed
    integer::status,ierr,itn,itq
    character(len=8)::env
    env=''
    call get_environment_variable('RAR_QUMOND_COMPOSITE_CONTINUUM',env,status=status)
    if(status/=0.or.trim(env)/='1')return
    if(qh_mpi)call fail('serial continuum diagnostic requested on distributed hierarchy')
    associate(mesh=>qh_composite_mesh)
    allocate(exact(mesh%n),rhs(mesh%n),pn(mesh%n),pq(mesh%n),ph(mesh%n),grad(3,mesh%n),gx(mesh%n),fq(mesh%n))
    k=2d0*acos(-1d0)/mesh%box
    exact=cos(k*mesh%center(1,:))/k
    rhs=-k*k*exact
    removed=sum(rhs*mesh%volume)/sum(mesh%volume)
    rhs=rhs-removed
    exact=exact-sum(exact*mesh%volume)/sum(mesh%volume)
    pn=0d0
    call composite_solve(mesh,rhs,pn,1d-9,1200,40,itn,resn,ierr)
    if(ierr/=0)call fail('continuum Newtonian solve')
    en=sqrt(sum(mesh%volume*(pn-exact)**2)/sum(mesh%volume*exact**2))
    gx=sin(k*mesh%center(1,:))
    call composite_slopes(mesh,pn,grad,ierr)
    if(ierr/=0)call fail('continuum Newtonian force')
    grad(1,:)=grad(1,:)+gx
    egn=sqrt(sum(mesh%volume*sum(grad**2,dim=1))/sum(mesh%volume*gx**2))
    external=[0d0,1d0,0d0]
    call composite_phantom(mesh,pn,1d0,4d0*acos(-1d0),external,ph,ierr)
    if(ierr/=0)call fail('continuum phantom source')
    rhs=rhs+4d0*acos(-1d0)*ph
    rhs=rhs-sum(rhs*mesh%volume)/sum(mesh%volume)
    pq=pn
    call composite_solve(mesh,rhs,pq,1d-9,1200,40,itq,resq,ierr)
    if(ierr/=0)call fail('continuum QUMOND solve')
    fq=0.5d0*(1d0+sqrt(1d0+4d0/sqrt(1d0+gx**2)))*gx
    call composite_slopes(mesh,pq,grad,ierr)
    if(ierr/=0)call fail('continuum QUMOND force')
    grad(1,:)=grad(1,:)+fq
    egq=sqrt(sum(mesh%volume*sum(grad**2,dim=1))/sum(mesh%volume*fq**2))
    write(*,*) 'RAR_QUMOND_CONTINUUM_V1',mesh%n,itn,itq,resn,resq,en,egn,egq,removed
    end associate
  end subroutine continuum_check

  subroutine qumond_check_checkpoint(generation)
    integer,intent(out)::generation
    if(qh_pressure_rescue) &
         call fail('pressure rescue diagnostic cannot write a checkpoint')
    if(.not.qh_evolve.or.evolution_open.or.published_epoch/=nstep_coarse-1.or. &
         published_generation/=source_generation.or.saved_time/=t.or.published_aexp/=aexp) &
         call fail('HDF5 checkpoint requires a completed synchronized QUMOND step')
    generation=source_generation
  end subroutine qumond_check_checkpoint

  subroutine qumond_evolution_begin()
    real(dp)::dt,amax,old_dt,width
    integer::lev,status,ios,source_mode
    integer(i8b)::leaves
    character(len=80)::env,filename
    if(.not.qh_evolve.or.evolution_open)call fail('invalid evolution begin phase')
    if(qh_checkpoint_restored.and.published_epoch<0)then
       if(nstep_coarse/=qh_checkpoint_step.or. &
            abs(texp-qh_checkpoint_proper_time)>32d0*spacing(max(1d0,abs(texp)))) &
            call fail('restored QUMOND clock does not match the checkpoint')
       source_mode=qumond_checkpoint_source_mode()
       if(source_mode/=qh_checkpoint_sources)then
          ! A checkpoint written with the capture guard reached this synchronized
          ! endpoint without a merge. Enable the new transaction from here forward.
          if(.not.qh_sink_capture.or.qh_checkpoint_sources/=source_mode-qh_capture_source_bit) &
               call fail('restored QUMOND source switches differ from the checkpoint')
          if(myid==1)write(*,*) 'RAR_QUMOND_CAPTURE_RESTART_V1',nstep_coarse,qh_checkpoint_sources,source_mode
       endif
       source_generation=qh_checkpoint_generation
       if(qh_mpi.and.qh_stellar_pic)call virtual_tree_fine(levelmin)
       if(qh_sink_sources)call native_sinks_sync_clouds(.true.)
       if(myid==1)write(*,*) 'RAR_QUMOND_RESTART_CLOCK_V1',nstep_coarse,t,texp
    endif
#ifdef PHASE0_STELLAR_ENRICHMENT
    if(qh_stellar_sources.and..not.use_channel_resolved_feedback()) &
         call fail('native stellar transaction requires channel-resolved feedback')
#endif
    call restrict_gas_and_ghosts()
    call qumond_publish_fixed_source()
    if(qh_pressure_rescue.and.pic)then
       if(composite_global_sum(partition,real(npart,dp))/=0d0) &
            call fail('pressure rescue diagnostic requires an empty particle roster')
    endif
    call refresh_gas_and_gravity_ghosts()
    old_dt=dtnew(levelmin)
    if(any(dtnew(levelmin:nlevelmax)/=old_dt.and.numbtot(1,levelmin:nlevelmax)>0)) &
         call fail('previous hierarchy timestep differs')
    rho_max(levelmin:nlevelmax)=max(physical_rho_max,tiny(1d0))
    do lev=levelmin,nlevelmax
       call newdt_fine(lev)
    enddo
    dt=minval(dtnew(levelmin:nlevelmax),mask=numbtot(1,levelmin:nlevelmax)>0)
    amax=composite_global_extreme(partition,maxval(sqrt(sum(saved_force(qh_composite_mesh%cell,:)**2,dim=2))), &
         minimum=.false.)
    width=composite_global_extreme(partition,minval(qh_composite_mesh%width(:qh_composite_mesh%n)),minimum=.true.)
    if(amax>0d0)dt=min(dt,courant_factor*sqrt(width/amax))
    env=''
    call get_environment_variable('RAR_QUMOND_EVOLVE_DT',env,status=status)
    if(status==0.and.len_trim(env)>0)then
       read(env,*,iostat=ios)old_dt
       if(ios/=0)call fail('invalid evolution timestep cap')
       if(.not.ieee_is_finite(old_dt).or.old_dt<=0d0)call fail('invalid evolution timestep cap')
       dt=min(dt,old_dt)
    endif
    dt=composite_global_extreme(partition,dt,minimum=.true.)
    if(pic)call native_particles_begin(dt)
    if(qh_sink_sources)call native_sinks_begin(dt)
    if(qh_mpi.and.pic)dt=composite_global_extreme(partition,dt,minimum=.true.)
    if(.not.ieee_is_finite(dt).or.dt<=0d0.or.t+dt<=t)call fail('invalid common evolution timestep')
    dtnew(levelmin:nlevelmax)=dt
    if(cosmo)proper_start=texp
    evolution_start=t;evolution_dt=dt;evolution_epoch=nstep_coarse;evolution_open=.true.
    env=''
    call get_environment_variable('RAR_QUMOND_GRAVITY_KICKS',env,status=status)
    if(status==0.and.trim(env)=='1')then
       if(qh_mpi)then
          write(filename,'("gravity_kicks_",I5.5,"_rank",I5.5,".tsv")')nstep_coarse,myid
       else
          write(filename,'("gravity_kicks_",I5.5,".tsv")')nstep_coarse
       endif
       open(newunit=qh_kick_unit,file=trim(filename),status='new',action='write',iostat=ios)
       if(ios/=0)call fail('gravity kick diagnostic exists or cannot be created')
       write(qh_kick_unit,'(A)') '# phase cell level rho_source rho_receiver halfdt force[3] oldp[3] oldE newp[3] newE'
    endif
    leaves=global_leaves()
    if(myid==1)write(*,*) 'RAR_QUMOND_EVOLVE_BEGIN_V1',nstep_coarse,t,dt,saved_time,leaves
  end subroutine qumond_evolution_begin

  subroutine qumond_evolution_end()
#ifdef PHASE0_STELLAR_ENRICHMENT
    use stellar_native_units, only: code_interval_to_age_gyr,units_ok
    real(dp)::clock_l,clock_t,clock_d,clock_v,clock_nh,clock_t2,elapsed_gyr
    integer::clock_status
#endif
    integer::i,j,n,ids(nvector),lev
    real(dp)::oldp(nvector,3),olde(nvector),clock_error,gas_mass
    if(.not.evolution_open.or.evolution_epoch/=nstep_coarse)call fail('invalid evolution end phase')
    clock_error=abs(t-(evolution_start+evolution_dt))
    if(clock_error>16d0*spacing(max(abs(t),abs(evolution_start),evolution_dt))) &
         call fail('hierarchy clock did not advance exactly once')
    if(any(dtnew(levelmin:nlevelmax)/=evolution_dt))call fail('recursive hierarchy timestep changed')
    if(cosmo)then
       ! update_time records the pre-advance factor once at the deepest occupied level.
       ! The old half-kick used the cached field in supercomoving units. Publish
       ! the transported gas with the new Poisson coefficient and a0 conversion.
       if(aexp_old_fine/=published_aexp.or..not.ieee_is_finite(aexp).or.aexp<published_aexp) &
            call fail('cosmological clock does not join the two gravity epochs')
#ifdef PHASE0_STELLAR_ENRICHMENT
       ! Proper time may be negative before the present epoch, but must advance.
       if(qh_stellar_pic.or.qh_kick_unit/=0)then
          if(.not.all(ieee_is_finite([proper_start,texp])).or.texp<=proper_start) &
               call fail('non-increasing stellar proper time')
          call units(clock_l,clock_t,clock_d,clock_v,clock_nh,clock_t2)
          call code_interval_to_age_gyr(texp-proper_start,clock_t,aexp,elapsed_gyr,clock_status)
          if(clock_status/=units_ok.or..not.ieee_is_finite(elapsed_gyr).or.elapsed_gyr<=0d0) &
               call fail('invalid stellar proper time interval')
          if(qh_kick_unit/=0.and.myid==1)then
             write(*,'(A,I0,5(1X,ES25.16E3))') 'RAR_QUMOND_SSP_CLOCK_V1 ',nstep_coarse, &
                  proper_start,texp,aexp,clock_t,elapsed_gyr
          endif
       endif
#endif
    endif
    if(qh_sink_sources)call native_sinks_drift(evolution_dt)
    if(pic)call native_particles_drift(evolution_dt)
    call restrict_gas_and_ghosts()
    call qumond_history_enter(1,levelmin)
    call qumond_publish_fixed_source()
    if(pic)call native_particles_finish(evolution_dt)
    if(qh_sink_sources)call native_sinks_finish(evolution_dt)
    associate(mesh=>qh_composite_mesh)
    do i=1,mesh%n,nvector
       n=min(nvector,mesh%n-i+1);ids=0;ids(1:n)=mesh%cell(i:i+n-1)
       oldp(1:n,:)=uold(ids(1:n),2:4);olde(1:n)=uold(ids(1:n),5)
       call synchydrofine1(ids,n,0.5d0*evolution_dt)
       if(qh_kick_unit/=0)then
          do j=1,n
             lev=mesh%level(i+j-1)
             call qumond_record_kick(1,ids(j),lev,uold(ids(j),1),uold(ids(j),1), &
                  0.5d0*evolution_dt,f(ids(j),:),oldp(j,:),olde(j),uold(ids(j),2:4),uold(ids(j),5))
          enddo
       endif
    enddo
    if(qh_kick_unit/=0)then
       close(qh_kick_unit);qh_kick_unit=0
    endif
    if(.not.all(ieee_is_finite(uold(mesh%cell,:))))call fail('nonfinite gas after endpoint kick')
    if(qh_pressure_rescue)then
       if(any(uold(mesh%cell,5)-0.5d0*sum(uold(mesh%cell,2:4)**2,dim=2)/uold(mesh%cell,1)<=0d0)) &
            call fail('pressure rescue diagnostic found nonpositive gas after endpoint kick')
    endif
    gas_mass=composite_global_sum(partition,sum(uold(mesh%cell,1)*mesh%volume))
    if(myid==1)write(*,*) 'RAR_QUMOND_EVOLVE_END_V1',nstep_coarse,evolution_start,t,evolution_dt,gas_mass
    end associate
    call restrict_gas_and_ghosts()
    evolution_open=.false.
  end subroutine qumond_evolution_end

  subroutine regrid_gas_inventory(mesh,inventory,scale)
    type(composite_mesh_t),intent(in)::mesh
    real(dp),intent(out)::inventory(nvar)
    real(dp),optional,intent(out)::scale(nvar)
    integer,parameter::block_size=256
    integer::v,first,last,n
    real(dp)::terms(block_size)
    real(selected_real_kind(33))::local,local_scale
    ! Millions of positive leaf masses accumulated in a single linear sum can
    ! exceed the regrid conservation tolerance through rounding alone. Sum
    ! short blocks in double precision and accumulate the blocks in extended
    ! precision. The absolute inventory uses the same quadrature and ordering.
    do v=1,nvar
       local=0;local_scale=0
       do first=1,mesh%n,block_size
          last=min(first+block_size-1,mesh%n);n=last-first+1
          terms(1:n)=uold(mesh%cell(first:last),v)*mesh%volume(first:last)
          local=local+sum(terms(1:n))
          if(present(scale))local_scale=local_scale+sum(abs(terms(1:n)))
       enddo
       inventory(v)=composite_global_sum(partition,real(local,dp))
       if(present(scale))scale(v)=composite_global_sum(partition,real(local_scale,dp))
    enddo
  end subroutine regrid_gas_inventory

  ! Initial vectors for a single solve, never a time level. The old active
  ! cell addresses alone are unsafe because refine_fine can recycle octs.
  ! Copy only spatially identical octs (including previously restricted
  ! parents). Prolong other octs from the new, synchronized parent level.
  subroutine prepare_regrid_guess()
    integer :: lev,j,grid,k,d,cell,parent,lo,hi,cols
    real(dp) :: slope(4,ndim),selected
    logical :: enabled,matched,carry
    enabled=qumond_pic_switch('RAR_QUMOND_REGRID_GUESS')
    selected=composite_global_sum(partition,merge(1d0,0d0,enabled))
    if(selected==0d0)return
    if(selected/=real(ncpu,dp))call fail('inconsistent regrid guess across ranks')
    if(allocated(regrid_guess))call fail('unused regrid guess')
    if(.not.all(qh_valid(:,levelmin:nlevelmax)).or.any(qh_time(:,levelmin:nlevelmax)/=t)) &
         call fail('regrid guess requires current potentials')
    cols=2
    carry=qumond_pic_switch('RAR_QUMOND_REGRID_SECANT')
    selected=composite_global_sum(partition,merge(1d0,0d0,carry))
    if(selected/=0d0.and.selected/=real(ncpu,dp))call fail('inconsistent regrid secant across ranks')
    if(carry)then
       remap_time=t
       remap_dt=t-qh_old_time(1,levelmin)
       carry=remap_dt>0d0.and.all(qh_old_time(:,levelmin:nlevelmax)==qh_old_time(1,levelmin))
       selected=composite_global_sum(partition,merge(1d0,0d0,carry))
       if(selected==real(ncpu,dp))cols=4
    endif
    allocate(regrid_guess(size(phi),cols))
    regrid_guess=0d0
    do lev=levelmin,nlevelmax
       if(numbtot(1,lev)==0)exit
       do j=1,active(lev)%ngrid
          grid=active(lev)%igrid(j)
          matched=grid<=size(qh_grid_level)
          if(matched)matched=qh_grid_level(grid)==lev
          if(matched)matched=all(qh_xg(grid,:)==xg(grid,:))
          if(matched)then
             do k=1,twotondim
                cell=ICELL_OF(grid,k)
                regrid_guess(cell,1:2)=qh_current(cell,:)
                if(cols==4)regrid_guess(cell,3:4)=qh_current(cell,:)-qh_previous(cell,:)
             enddo
          else if(lev>levelmin)then
             parent=father(grid)
             if(parent<=0.or.parent>size(phi))call fail('invalid regrid parent')
             slope=0d0
             do d=1,ndim
                lo=nbor(grid,2*d-1);hi=nbor(grid,2*d)
                if(min(lo,hi)<=0.or.max(lo,hi)>size(phi))cycle
                ! A child centre lies one quarter parent width off centre.
                slope(1:cols,d)=0.125d0*(regrid_guess(hi,:)-regrid_guess(lo,:))
             enddo
             do k=1,twotondim
                cell=ICELL_OF(grid,k)
                regrid_guess(cell,:)=regrid_guess(parent,:)
                do d=1,ndim
                   regrid_guess(cell,:)=regrid_guess(cell,:)+merge(1d0,-1d0,btest(k-1,d-1))*slope(1:cols,d)
                enddo
             enddo
          endif
       enddo
       if(qh_mpi.and.lev<nlevelmax)then
          do k=1,cols
             call make_virtual_fine_dp(regrid_guess(1,k),lev)
          enddo
       endif
    enddo
  end subroutine prepare_regrid_guess

  subroutine qumond_regrid_endpoint()
    real(dp),allocatable :: bh_velocity(:,:)
    logical :: marked
    real(dp) :: participants
    integer::lev,created,destroyed,export_status,added
    integer(i8b)::previous_leaves,new_leaves
    real(dp),allocatable::before_cells(:,:)
    character(len=8)::export_env
    logical::export_remap,topology_changed
    real(dp)::before(nvar),after(nvar),scale(nvar),mass_error
    if(.not.qh_regrid.or.evolution_open.or.saved_time/=t.or.published_epoch/=nstep_coarse) &
         call fail('regridding requires a synchronized completed endpoint')
    export_env=''
    call get_environment_variable('RAR_QUMOND_COMPOSITE_EXPORT',export_env,status=export_status)
    export_remap=export_status==0.and.trim(export_env)=='1'
    if(export_remap)before_cells=uold(qh_composite_mesh%cell,:)
    ! The previous gravity half-kick and gas restriction have completed at
    ! every level. Mark from fine to coarse, then apply from coarse to fine.
    do lev=nlevelmax-1,levelmin,-1
       if(numbtot(1,lev)==0)cycle
       marked=.false.
       if(qh_stellar_pic.and.numbtot(1,lev+1)>0)then
          call mark_particles_children(qh_composite_mesh,lev+1,marked)
          if(qh_sink_sources)call mark_sinks_children(qh_composite_mesh,lev+1,marked)
          if(qh_mpi)then
             participants=composite_global_sum(partition,merge(1d0,0d0,marked))
             if(participants/=0d0.and.participants/=real(ncpu,dp))call fail('inconsistent cloud levels across ranks')
          endif
       endif
       if(marked)then
          if(balance)call fail('cloud protection during load balance')
          call init_flag(lev)
          call protect_cloud_parents(lev,qh_mpi,added)
          nflag=nflag+added
          call finish_flag_fine(lev,1)
       else
          call flag_fine(lev,1)
       endif
    enddo
    call regrid_gas_inventory(qh_composite_mesh,before,scale)
    if(.not.all(ieee_is_finite(before)).or..not.all(ieee_is_finite(scale)).or.before(1)<=0d0) &
         call fail('invalid gas inventory before regrid')
    if(qh_stellar_pic)call native_particle_remap(qh_composite_mesh,.false.)
    if(qh_sink_sources)bh_velocity=vsink(:nsink,:)
    created=0;destroyed=0
    do lev=levelmin,nlevelmax-1
       if(numbtot(1,lev)==0)exit
       ncreate=0;nkill=0
       call refine_fine(lev)
       created=created+ncreate
       destroyed=destroyed+nkill
       call build_comm(lev+1)
       if(qh_mpi)then
          call make_virtual_fine_int(cpu_map(1),lev+1)
          call refresh_gas_level(lev+1)
       endif
    enddo
    if(qh_sink_sources)then
       if(.not.native_sinks_cached())call fail('remap changed BH')
       if(any(vsink(:nsink,:)/=bh_velocity))call fail('remap changed BH velocity')
    endif
    topology_changed=composite_global_sum(partition,merge(1d0,0d0,created/=0.or.destroyed/=0))>0d0
    if(.not.topology_changed)then
       if(qh_stellar_pic)call native_particle_remap(qh_composite_mesh,.true.)
       return
    endif
    previous_leaves=global_leaves()
    if(export_remap)call export_regrid_gas('before',qh_composite_mesh,before_cells)
    ! Keep the optional Krylov seed separate from both gravity time levels.
    ! Do not advance the epoch or apply a second kick on a change of mesh.
    call prepare_regrid_guess()
    call qumond_discard_cell_history()
    deallocate(saved_phi,saved_force,saved_rho,saved_gas)
    published_epoch=-1
    call restrict_gas_and_ghosts()
    call qumond_history_enter(1,levelmin)
    call build_runtime_mesh()
    call regrid_gas_inventory(qh_composite_mesh,after)
    if(.not.all(ieee_is_finite(after)))call fail('nonfinite gas inventory after regrid')
    mass_error=abs(after(1)-before(1))/before(1)
    if(mass_error>1d-12)call fail('gas mass changed during regrid')
    if(qh_stellar_pic)then
       if(any(abs(after-before)>1d-11*scale))call fail('nonconservative stellar gas remap')
       call native_particle_remap(qh_composite_mesh,.true.)
    endif
    if(export_remap)call export_regrid_gas('after',qh_composite_mesh,uold(qh_composite_mesh%cell,:))
    call qumond_publish_fixed_source(regridded=.true.)
    call refresh_gas_and_gravity_ghosts()
    new_leaves=global_leaves()
    if(myid==1)then
       if(qh_mpi)then
          write(*,*) 'RAR_QUMOND_MPI_REGRID_V1',nstep_coarse,t,previous_leaves,new_leaves
       else
          write(*,*) 'RAR_QUMOND_REGRID_V1',nstep_coarse,t,created,destroyed,previous_leaves,new_leaves
       endif
       write(*,*) 'RAR_QUMOND_REGRID_INVENTORY_V1',nstep_coarse,t, &
         (after-before)/max(scale,tiny(1d0))
    endif
  end subroutine qumond_regrid_endpoint

  subroutine export_regrid_gas(phase,mesh,gas)
    character(len=*),intent(in)::phase
    type(composite_mesh_t),intent(in)::mesh
    real(dp),intent(in)::gas(:,:)
    character(len=80)::filename
    integer::unit,ios,i,ijk(3)
    if(qh_mpi)then
       write(filename,'("gas_regrid_",I5.5,"_",A,"_rank",I5.5,".tsv")')nstep_coarse,phase,myid
    else
       write(filename,'("gas_regrid_",I5.5,"_",A,".tsv")')nstep_coarse,phase
    endif
    open(newunit=unit,file=trim(filename),status='new',action='write',iostat=ios)
    if(ios/=0)call fail('cannot create remap gas inventory')
    write(unit,'(A,1X,I0,3(1X,ES24.16),1X,I0)') '# remap',nstep_coarse,t,aexp,mesh%box,nvar
    do i=1,mesh%n
       ijk=floor(mesh%center(:,i)/mesh%width(i))
       write(unit,'(4(I0,1X),*(ES24.16,1X))') mesh%level(i),ijk,gas(i,:)
    enddo
    close(unit)
  end subroutine export_regrid_gas

  subroutine sink_capture_budget(budget,kinetic,momentum_scale)
    real(dp),intent(out)::budget(13),kinetic,momentum_scale(3)
    real(dp)::momentum(nsink,3)
    integer::d
    do d=1,3
       momentum(:,d)=msink(:nsink)*vsink(:nsink,d)
    enddo
    momentum_scale=sum(abs(momentum),dim=1)
    kinetic=0.5d0*sum(msink(:nsink)*sum(vsink(:nsink,:)**2,dim=2))
    budget=[sum(msink(:nsink)),sum(momentum,dim=1),sum(dMsmbh(:nsink)),sum(Esave(:nsink)), &
         sum(agn_pending_erg(:nsink)),sum(agn_mechanical_pending(:,:nsink),dim=2), &
         sum(dMBH_coarse(:nsink)),sum(dMEd_coarse(:nsink))]
  end subroutine sink_capture_budget

  subroutine qumond_capture_endpoint()
    real(dp)::before(13),after(13),scale(13),momentum_before(3),momentum_after(3),kinetic_before,kinetic_after
    integer::old_count,old_serial
    if(evolution_open.or.qh_seed_window.or.qh_capture_window)call fail('invalid QUMOND sink capture phase')
    old_count=nsink;old_serial=nindsink
    call sink_capture_budget(before,kinetic_before,momentum_before)
    qh_capture_window=.true.
    call create_sink
    qh_capture_window=.false.
    if(nsink<1.or.nsink>old_count.or.nindsink/=old_serial)call fail('invalid sink capture count')
    call native_sinks_sync_clouds(.true.)
    if(nsink==old_count)return
    call sink_capture_budget(after,kinetic_after,momentum_after)
    scale=max(abs(before),abs(after),tiny(1d0))
    scale(2:4)=max(scale(2:4),momentum_before,momentum_after)
    if(.not.all(ieee_is_finite([before,after,scale,kinetic_before,kinetic_after])).or. &
         any(abs(after-before)>1d-12*scale).or.kinetic_after>kinetic_before*(1d0+1d-12)) &
         call fail('QUMOND capture changed mass, momentum or accretion and feedback budgets')
    if(myid==1)write(*,*) 'RAR_QUMOND_CAPTURE_V1',nstep_coarse,t,old_count,nsink,kinetic_before-kinetic_after
  end subroutine qumond_capture_endpoint

  subroutine qumond_stellar_endpoint()
    integer :: lev,ivar,i,prior_sinks,prior_serial
    real(dp),allocatable :: before_seed_mass(:),seed_x(:,:),seed_v(:,:),pending(:),mechanical(:,:),fuel(:),stored(:)
    integer,allocatable :: prior_ids(:)
    logical :: try_capture
    if(.not.qh_stellar_sources.or.evolution_open.or.saved_time/=t.or.published_generation/=source_generation) &
         call fail('stellar source transaction requires a synchronized completed endpoint')
    associate(mesh=>qh_composite_mesh)
    ! The old roster has already completed both KDK kicks. Only migrate
    ! now, before level-local stellar sources use the containing leaves.
    if(.not.qh_mpi)call native_stellar_begin(mesh,use_mond)
    call native_particles_partition_levels()
    if(qh_mpi)call native_stellar_begin(mesh,use_mond)
    call diag_rar_global_inventory('before_native_return')
    ! Initialize EVERY level before any deposit; a later set_unew must not
    ! overwrite a deposit made near a refinement boundary.
    do lev=levelmin,nlevelmax
       call set_unew(lev)
    enddo
    do lev=levelmin,nlevelmax
       call thermal_feedback(lev)
    enddo
    do lev=nlevelmax,levelmin,-1
       do ivar=1,nvar
          call make_virtual_reverse_dp(unew(1,ivar),lev)
       enddo
    enddo
    do lev=levelmin,nlevelmax
       do i=1,size(qh_cell_level)
          if(qh_cell_level(i)/=lev)cycle
          if(son(i)>0.and.any(unew(i,:)/=uold(i,:))) &
               call fail('stellar source deposited into a covered cell')
       enddo
    enddo
    if(.not.all(ieee_is_finite(unew(mesh%cell,:))).or.any(unew(mesh%cell,1)<smallr)) &
         call fail('invalid stellar receiver state')
    if(qh_pressure_rescue)then
       if(any(unew(mesh%cell,:)/=uold(mesh%cell,:))) &
            call fail('pressure rescue diagnostic encountered stellar feedback')
    endif
    ! set_uold also adds a gravity half-source and must not be used here.
    uold(mesh%cell,:)=unew(mesh%cell,:)
    call restrict_gas_and_ghosts()
    call diag_rar_global_inventory('after_native_return')
    if(qh_sink_sources)then
       ! SSP used partitioned level-local lists. create_sink starts by
       ! repartitioning canonical base lists and clears child headers, so
       ! restore that precondition before entering it.
       call native_particles_merge_levels()
       call native_sinks_sync_clouds(.true.)
       call native_sinks_inventory(mesh,'before_creation')
       prior_sinks=nsink
       if(.not.qh_fresh_sink.or.qh_sequential_seed)prior_ids=idsink(:nsink)
       qh_seed_window=qh_fresh_sink.and.prior_sinks==0.and..not.qh_sequential_seed
       if(qh_seed_window)call diag_rar_global_inventory('before_native_seed')
       call create_sink
       if(qh_seed_window)call diag_rar_global_inventory('after_native_seed')
       qh_seed_window=.false.
       if(qh_fresh_sink.and..not.qh_sequential_seed)then
          if(nsink<prior_sinks.or.nsink>1)call fail('unexpected composite seed transition')
       else
          if(nsink/=prior_sinks)call fail('preloaded composite sink count changed')
          if(any(idsink(:nsink)/=prior_ids))call fail('preloaded composite sink identities changed')
       endif
       call native_sinks_inventory(mesh,'after_creation')
       ! create_sink returns canonical base lists. Repartition before donor
       ! updates, using the already sampled common-time Bondi gas moments.
       call native_particles_partition_levels()
       if(bondi.and.nsink>0)call kjhan_refresh_canonical_sink_map
       call native_sinks_inventory(mesh,'before_accretion')
       ! Newborns did not experience the just-completed interval.
       if(bondi.and.prior_sinks>0)then
          do lev=nlevelmax,levelmin,-1
             call grow_bondi(lev)
          enddo
       endif
       call restrict_gas_and_ghosts()
       call native_sinks_sync_clouds(.false.)
       call native_sinks_inventory(mesh,'after_accretion')
       call native_sinks_inventory(mesh,'before_feedback')
       if(sink_AGN.and.prior_sinks>0)call AGN_feedback
       call restrict_gas_and_ghosts()
       call native_sinks_inventory(mesh,'after_feedback')
       ! Accretion and AGN sources belong to the bodies that completed the kick.
       try_capture=qh_sink_capture.and.prior_sinks>1
       if(try_capture.or.qh_sequential_seed)then
          call native_particles_merge_levels()
          call native_sinks_sync_clouds(.true.)
       endif
       if(try_capture)then
          call qumond_capture_endpoint()
          prior_sinks=nsink
          prior_ids=idsink(:nsink)
       endif
       if(qh_sequential_seed)then
          prior_serial=nindsink
          before_seed_mass=msink(:prior_sinks)
          seed_x=xsink(:prior_sinks,:);seed_v=vsink(:prior_sinks,:)
          pending=agn_pending_erg(:prior_sinks);mechanical=agn_mechanical_pending(:,:prior_sinks)
          fuel=dMsmbh(:prior_sinks);stored=Esave(:prior_sinks)
          call diag_rar_global_inventory('before_native_seed')
          qh_seed_start=prior_sinks
          qh_seed_window=.true.
          call create_sink
          qh_seed_window=.false.
          qh_seed_start=0
          if(nsink<prior_sinks.or.nsink>prior_sinks+1.or.nindsink-prior_serial/=nsink-prior_sinks) &
               call fail('invalid sequential seed transition')
          if(any(idsink(:prior_sinks)/=prior_ids).or.any(msink(:prior_sinks)/=before_seed_mass)) &
               call fail('seeding changed an existing physical sink')
          if(any(xsink(:prior_sinks,:)/=seed_x).or.any(vsink(:prior_sinks,:)/=seed_v).or. &
               any(agn_pending_erg(:prior_sinks)/=pending).or.any(agn_mechanical_pending(:,:prior_sinks)/=mechanical).or. &
               any(dMsmbh(:prior_sinks)/=fuel).or.any(Esave(:prior_sinks)/=stored)) &
               call fail('seeding changed an existing orbit or AGN budget')
          if(nsink>prior_sinks)then
             if(idsink(nsink)/=nindsink.or.agn_pending_erg(nsink)/=0d0.or. &
                  any(agn_mechanical_pending(:,nsink)/=0d0).or.dMsmbh(nsink)/=0d0.or.Esave(nsink)/=0d0) &
                  call fail('new sink inherited feedback or a stale identity')
             if(myid==1)write(*,*) 'RAR_SEQUENTIAL_SEED_V1',nstep_coarse,prior_sinks,nsink,idsink(nsink),msink(nsink)
          endif
          call diag_rar_global_inventory('after_native_seed')
          call native_sinks_sync_clouds(.true.)
          call native_particles_partition_levels()
          if(bondi.and.nsink>0)call kjhan_refresh_canonical_sink_map
          call restrict_gas_and_ghosts()
       else if(try_capture)then
          call native_particles_partition_levels()
       endif
    endif
    if(cooling)call diag_rar_cool_all_levels()
    call restrict_gas_and_ghosts()
    call diag_rar_global_inventory('before_native_birth')
    do lev=nlevelmax,levelmin,-1
       if(qh_mpi.and.numbtot(1,lev)==0)cycle
       call star_formation(lev)
       ! Star formation writes gas only on lev. The finer levels
       ! already hold their restricted and exchanged state.
       call restrict_gas_and_ghosts(lev)
    enddo
    call diag_rar_global_inventory('after_native_birth')
    if(qh_pressure_rescue)then
       if(composite_global_sum(partition,real(npart,dp))/=0d0) &
            call fail('pressure rescue diagnostic encountered star formation')
    endif
    if(.not.qh_mpi)call native_particles_merge_levels()
    call native_stellar_reconcile(mesh,use_mond)
    if(qh_sink_sources)call native_sinks_reconcile(mesh)
    if(source_generation==huge(source_generation))call fail('physical source generation overflow')
    source_generation=source_generation+1
    call qumond_publish_fixed_source()
    ! Refresh acceleration for the next interval only. There is no third
    ! gravity kick, newborn drift, or rotation of distinct-time histories.
    call refresh_gas_and_gravity_ghosts()
    write(*,*) 'RAR_NATIVE_STELLAR_ENDPOINT_V1',nstep_coarse,t,source_generation, &
         sum(uold(mesh%cell,1)*mesh%volume)
    end associate
  end subroutine qumond_stellar_endpoint

  subroutine restrict_gas_and_ghosts(changed_level)
    integer,intent(in),optional::changed_level
    integer::lev,upper_level
    upper_level=nlevelmax
    if(qh_mpi.and.present(changed_level))upper_level=changed_level
    do lev=upper_level,1,-1
       call upload_fine(lev)
       if(qh_mpi)call refresh_gas_level(lev)
    enddo
    if(.not.qh_mpi)call refresh_gas_and_gravity_ghosts()
  end subroutine restrict_gas_and_ghosts

  subroutine refresh_gas_level(lev)
    integer,intent(in)::lev
    integer::v
    if(numbtot(1,lev)==0)return
    do v=1,nvar
       call make_virtual_fine_dp(uold(1,v),lev)
    enddo
  end subroutine refresh_gas_level

  subroutine refresh_gas_and_gravity_ghosts()
    integer::lev,d
    do lev=1,nlevelmax
       if(numbtot(1,lev)==0)cycle
       call refresh_gas_level(lev)
       call make_virtual_fine_dp(phi(1),lev)
       do d=1,3
          call make_virtual_fine_dp(f(1,d),lev)
       enddo
    enddo
  end subroutine refresh_gas_and_gravity_ghosts

  subroutine qumond_restore_published()
    if(.not.allocated(saved_phi).or.published_epoch/=nstep_coarse)call fail('stale publication')
    if(cosmo.and.aexp/=published_aexp)call fail('scale factor changed since gravity publication')
    phi=saved_phi;f=saved_force;rho=saved_rho
  end subroutine

  integer(i8b) function global_leaves() result(leaves)
    leaves=nint(composite_global_sum(partition,real(qh_composite_mesh%n,dp)),kind=i8b)
  end function

  subroutine fail(reason)
    character(len=*),intent(in)::reason
    write(*,*) 'QUMOND composite publication failed: ',trim(reason)
    call qumond_history_abort()
  end subroutine
end module qumond_composite_runtime
