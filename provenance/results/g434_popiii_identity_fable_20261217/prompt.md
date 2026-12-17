# Design review: bind Pop III source to HDF5 restart identity

Q-GOAL first: assess need for reproducible stellar feedback in the LCDM/QUMOND galaxy comparison, cooling, metals, star/AGN feedback, no dust or RT. Q-LEAN second: minimize extra framework and tests. This is a text-only review; do not claim to run or read any other files.

Source inspection shows the HDF5 user-selected stellar-source identity compares the array returned by phase0_source_identity exactly, but that array currently includes enriched yield tables and SN Ia contract only; it never adds the compile-time RAR_POPIII branch, its IMF, its lifetime table, or its Pop III yields. Thus snapshots written by otherwise matching PopIII-enabled and disabled binaries may have identical source identities even though zero-metallicity feedback behavior differs. A separate fresh-run-only clamp has conditional tag 13. Both adaptive birth selection and the PopIII source currently reject restart. A preserved older 44MB checkpoint used RAR_POPIII but has no PopIII identity; do not silently bless or modify it.

Candidate: append an explicit version tag and all *consumed* PopIII model values to the source identity only in RAR_POPIII builds: the IMF bounds, exponent and assumed event energy as constants shared with p3_source, p3_mass, p3_life_mass, p3_life_myr, p3_grid (including all 120 x 12 values). This changes RAR_POPIII checkpoint identity deliberately, keeping non-POPIII identity byte-compatible. For a bounded experimental restart guard test, create a fresh continuous reference and checkpoint with the same new binary, then resume it; old checkpoints reject explicitly. Restrict trial to the 1-rank native-LCDM adaptive birth fixture, no floor, keep all unrelated guards, compare same-epoch star IDs/state, gas, sink and budget to continuous. Tiny sample: one mid-checkpoint + one final snapshot each trajectory, budget cap 512MiB. Do not enable this in current production runs or relax QUMOND MPI restrictions. Comment on whether source identity covers all model-affecting constants, risks from identity change and old checkpoints, code placement versus thread/rank initialization, and minimally necessary tests. Identify if selecting the prior failed closed behavior rather than an exact-content identity is safer.

## Actual source identity function

```fortran
  subroutine phase0_source_identity(values,ierr)
    real(stellar_dp),allocatable,intent(out)::values(:)
    integer,intent(out)::ierr
    real(stellar_dp)::labels(7*128)
    real(stellar_dp),allocatable::snia_values(:)
#ifdef STELLAR_RADIOACTIVE
    real(stellar_dp),allocatable::radioactive_values(:)
#endif
    character(len=128)::names(7)
    integer::i,j,k
    call phase0_prepare_sources(ierr)
    if(ierr/=0)return
    if(.not.yield_table%high_mass_ready)then
       ierr=6
       return
    endif
    names(:4)=yield_table%high_mass_identity
    names(5)=high_mass_model;names(6)=stellar_fate_policy;names(7)='wind_linear_terminal_step_mass_fraction_v1'
    k=0
    do i=1,7
       do j=1,128
          k=k+1;labels(k)=iachar(names(i)(j:j))
       enddo
    enddo
    ! Checkpoint the actual consumed values, not a path or user-supplied hash.
    values=[1d0,real(yield_table%n_rows,stellar_dp),real(size(yield_table%hm_mass),stellar_dp), &
         real(default_imf_id,stellar_dp),real(population_model_id,stellar_dp),configured_binary_fraction, &
         configured_imf_mass_min,configured_imf_mass_max,high_mass_max_remnant_adjust_fraction, &
         merge(1d0,0d0,enable_wind),merge(1d0,0d0,enable_agb),merge(1d0,0d0,enable_snii), &
         merge(1d0,0d0,enable_snia),merge(1d0,0d0,enable_pisn),merge(1d0,0d0,active_element), &
         configured_channel_mass_min,configured_channel_mass_max,labels, &
         real(yield_table%channel,stellar_dp),yield_table%initial_mass,yield_table%birth_metallicity, &
         yield_table%age_gyr,yield_table%returned_mass,yield_table%remnant_mass,yield_table%energy, &
         reshape(yield_table%momentum,[yield_table%n_rows*3]), &
         reshape(yield_table%ejected_mass,[yield_table%n_rows*n_stellar_elements]), &
         reshape(yield_table%net_yield,[yield_table%n_rows*n_stellar_elements]), &
         yield_table%hm_mass,yield_table%hm_z,yield_table%hm_age,yield_table%hm_remnant,yield_table%hm_adjustment]
    ! Keep existing exact-Z, SNIa-off checkpoints readable. Extensions bind
    ! the new Z policy and EVERY consumed SNIa contract value, not just labels.
    if(lowz_table_floor_enabled)values=[values,13d0,1d0,lowz_table_min]
    if(yield_table%high_mass_linear_z)values=[values,2d0,1d0]
    if(yield_table%high_mass_version==4)values=[values,10d0,4d0,real(yield_table%hm_fate,stellar_dp)]
    if(yield_table%high_mass_version==5)values=[values,11d0,5d0, &
         real(yield_table%hm_fate,stellar_dp),real(yield_table%hm_terminal_channel,stellar_dp), &
         real(yield_table%hm_remnant_kind,stellar_dp),yield_table%hm_radiation_stop]
    if(yield_table%net_yield_diagnostic_unavailable)values=[values,5d0,1d0]
    if(any(yield_table%net_yield_channel_available).and..not.all(yield_table%net_yield_channel_available)) &
         values=[values,8d0,merge(1d0,0d0,yield_table%net_yield_channel_available)]
    if(allocated(yield_table%agb_terminal_row))values=[values,6d0,1d0]
    if(allocated(yield_table%agb_terminal_jump_fraction))then
       if(any(yield_table%agb_terminal_jump_fraction/=1d0)) &
            values=[values,9d0,yield_table%agb_terminal_jump_fraction]
    endif
    if(allocated(yield_table%agb_remnant_kind))then
       if(any(yield_table%agb_remnant_kind/=0))values=[values,7d0,real(size(yield_table%agb_remnant_kind),stellar_dp), &
            real(yield_table%agb_remnant_kind,stellar_dp)]
    endif
    if(enable_agb.or.(enable_wind.and.configured_channel_mass_min(1)<40d0).or. &
         (enable_snii.and.configured_channel_mass_min(3)<40d0))values=[values,4d0,1d0]
    if(enable_snia)then
       call phase0_snia_identity(snia_values)
       values=[values,3d0,snia_values]
    endif
#ifdef STELLAR_RADIOACTIVE
    if(trim(configured_radioactive_model)/='none')then
       call radioactive_source_identity(radioactive_values)
       values=[values,12d0,real(iradioactive,stellar_dp),real(iradioactive+1,stellar_dp),radioactive_values]
    endif
#endif
  end subroutine phase0_source_identity


```

## HDF5 checkpoint identity
```fortran
subroutine stellar_feedback_hdf5_identity(grp,writing)
  use amr_commons
  use ramses_hdf5_io
  use stellar_enrichment_config, only: user_source_model_requested
  use stellar_ramses_runtime, only: phase0_source_identity
  implicit none
  include 'mpif.h'
  integer(HID_T),intent(in)::grp
  logical,intent(in)::writing
  real(dp),allocatable::values(:),saved(:)
  logical::exists
  integer::enabled,stored,status,nlocal
  enabled=merge(1,0,user_source_model_requested())
  if(writing)then
     call hdf5_write_attr_int(grp,'stellar_source_model_enabled',enabled)
  else
     call h5aexists_f(grp,'stellar_source_model_enabled',exists,status)
     call require_ok(status)
     stored=0
     if(exists)then
        call hdf5_read_attr_int_checked(grp,'stellar_source_model_enabled',stored,status)
        call require_ok(status)
     endif
     ! No silent activation, deactivation or legacy migration on restart.
     call require_ok(merge(0,1,enabled==stored))
  endif
  if(enabled==0)return
  call phase0_source_identity(values,status)
  call require_ok(status)
  if(writing)then
     nlocal=0
     if(myid==1)nlocal=size(values)
     call hdf5_write_dataset_1d_dp(grp,'stellar_source_model_values',values,nlocal,0_i8b,int(size(values),i8b))
  else
     allocate(saved(size(values)))
     call hdf5_read_dataset_1d_dp_checked(grp,'stellar_source_model_values',saved,size(saved), &
          0_i8b,int(size(saved),i8b),status)
     call require_ok(status)
     call require_ok(merge(0,1,all(saved==values)))
     if(myid==1)write(*,*) 'STELLAR_SOURCE_RESTART_IDENTITY_PASS'
  endif
contains
  subroutine require_ok(local_status)
    integer,intent(in)::local_status
    integer::global_status,info
    call MPI_Allreduce(abs(local_status),global_status,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
    if(global_status/=0.or.info/=0)then
       if(myid==1)write(*,*) 'ERROR: stellar source restart identity mismatch or invalid source input'
       call MPI_Abort(MPI_COMM_WORLD,1,info)
    endif
  end subroutine require_ok
end subroutine stellar_feedback_hdf5_identity
```

## Full PopIII source
```fortran
  ! Restricted primordial SSP only. Heger & Woosley 2010, VizieR J/ApJ/724/341
  ! S4 1.2 B no mixing, Schaerer 2002 Table 4 no-mass-loss lifetimes.
  ! Salpeter over 10-100 Msun. Terminal release, no separate wind or Ia.
  real(stellar_dp) function p3_turnoff(t_myr) result(m)
    real(stellar_dp),intent(in)::t_myr
    real(stellar_dp)::w
    integer::i
    m=100d0
    if(t_myr<=p3_life_myr(size(p3_life_myr)))return
    do i=2,size(p3_life_myr)
       if(t_myr>=p3_life_myr(i))then
          w=log(t_myr/p3_life_myr(i))/log(p3_life_myr(i-1)/p3_life_myr(i))
          m=max(10d0,min(100d0,p3_life_mass(i)*(p3_life_mass(i-1)/p3_life_mass(i))**w))
          return
       endif
    enddo
  end function

  subroutine p3_integral(lo,hi,gas,events,dead)
    real(stellar_dp),intent(in)::lo,hi
    real(stellar_dp),intent(out)::gas(12),events,dead
    real(stellar_dp),parameter::norm=(10d0**(-0.35d0)-100d0**(-0.35d0))/0.35d0
    real(stellar_dp)::a,b,x,y,n,dm,w,h
    integer::i
    gas=0d0
    events=0d0
    dead=0d0
    do i=1,size(p3_mass)-1
       x=p3_mass(i)
       y=p3_mass(i+1)
       a=max(x,lo)
       b=min(y,hi)
       if(b<=a)cycle
       ! Integrate 1 and M against M^-2.35. Use a midpoint for narrow
       ! slices to avoid cancellation when the two limits nearly coincide.
       h=(b-a)/a
       if(h<1d-7)then
          n=(b-a)*((a+b)*0.5d0)**(-2.35d0)/norm
          dm=n*(a+b)*0.5d0
       else
          n=(a**(-1.35d0)-b**(-1.35d0))/(1.35d0*norm)
          dm=(a**(-0.35d0)-b**(-0.35d0))/(0.35d0*norm)
       endif
       w=(dm-x*n)/(y-x)
       gas=gas+(n-w)*p3_grid(i,:)+w*p3_grid(i+1,:)
       events=events+n
       dead=dead+dm
    enddo
  end subroutine

  subroutine p3_source(birth,t0,t1,src,budget,status_p3)
    use stellar_enrichment_contract,only:clear_source
    use stellar_population_ledger,only:clear_population_ledger
    real(stellar_dp),intent(in)::birth,t0,t1
    type(stellar_source_t),intent(out)::src
    type(stellar_population_ledger_t),intent(out)::budget
    integer,intent(out)::status_p3
    real(stellar_dp)::gas(12),cum(12),lo,hi,n,nd,dead,dm
    status_p3=5
    call clear_source(src)
    call clear_population_ledger(budget)
    if(.not.all(ieee_is_finite([birth,t0,t1])).or.birth<=0.or.t0<0.or.t1<=t0)return
    lo=p3_turnoff(t1*1000d0)
    hi=p3_turnoff(t0*1000d0)
    call p3_integral(lo,hi,gas,n,dm)
    call p3_integral(lo,100d0,cum,nd,dead)
    if(any(gas<0).or.any(cum<0).or.sum(gas)>dm.or.sum(cum)>dead.or.dead>1d0+1d-12)return
    src%returned_mass=birth*sum(gas)
    src%ejected_mass=birth*gas(1:11)
    src%energy=birth*n*1.2d51
    src%channel_energy(channel_snii)=src%energy
    src%channel_returned_mass(channel_snii)=src%returned_mass
    src%channel_ejected_mass(channel_snii,:)=src%ejected_mass
    budget%initial_mass=birth
    budget%returned_mass=birth*sum(cum)
    budget%living_mass=birth*max(0d0,1d0-dead)
    ! Implied retained mass, not a tabulated remnant mass.
    budget%remnant_mass=birth*(dead-sum(cum))
    budget%tracked_ejecta_mass=birth*sum(cum(1:11))
    budget%untracked_ejecta_mass=birth*cum(12)
    budget%channel_returned_mass(channel_snii)=budget%returned_mass
    budget%channel_remnant_mass(channel_snii)=budget%remnant_mass
    budget%channel_tracked_ejecta_mass(channel_snii)=budget%tracked_ejecta_mass
    budget%channel_untracked_ejecta_mass(channel_snii)=budget%untracked_ejecta_mass
    status_p3=0
  end subroutine

```

## Existing birth-map guard
```fortran
  pure logical function rar_birth_map_valid()
    ! read_hydro_params sees the raw IC and mass arrays before the level shift.
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    implicit none
    integer :: ninput,finest,parents
    real(dp) :: dm_mass
    rar_birth_map_valid=ic_refmap_fixed.and.ivar_refine==0
    if(.not.rar_adaptive_birth)return
    rar_birth_map_valid=.false.
    if(ic_refmap_fixed.or.ivar_refine/=18.or.filetype/='grafic'.or..not.poisson)return
    if(gpu_particle.or.gpu_poisson.or.gpu_fft.or.void_refine.or.void_web_refine)return
    if(use_fdm.or.use_neutrino.or.sidm.or.use_mond.or.nrestart/=0)return
    if(.not.all(ieee_is_finite([omega_b,omega_m,mass_cut_refine,var_cut_refine,rar_birth_cut])))return
    if(omega_b<=0._dp.or.omega_m<=omega_b)return
    if(var_cut_refine/=0.5_dp.or.rar_birth_cut<var_cut_refine)return
    parents=nlevelmax-levelmin
    ninput=count(initfile/=' ')
    if(levelmin<1.or.nlevelmax>MAXLEVEL.or.ninput<2.or.ninput>parents)return
    if(any(initfile(:ninput)==' '))return
    if(.not.all(ieee_is_finite(m_refine(:parents))))return
    if(any(m_refine(:parents)<=0._dp))return
    finest=levelmin+ninput-1
    if(rar_birth_level<finest)return
    dm_mass=(1._dp-omega_b/omega_m)*0.5_dp**(3*finest)
    if(dm_mass<=0._dp.or.mass_cut_refine<=dm_mass.or.mass_cut_refine>8._dp*dm_mass)return
    rar_birth_map_valid=.true.
  end function rar_birth_map_valid


```
