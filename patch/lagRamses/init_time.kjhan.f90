subroutine init_time
  use amr_commons
  use hydro_commons
  use pm_commons
  use cooling_module
  use dust_mass_physics, only: dust_mass_enabled,dust_cooling
#ifdef RT
  use rt_cooling_module
#endif
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::i,Nmodel,info_diag
  real(kind=8)::T2_sim
#ifdef grackle
  integer:: iresult, initialize_grackle, UVbackground
  real(kind=8)::density_units,length_units,time_units,velocity_units,temperature_units,a_units=1.0,a_value=1.0
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  logical::file_exists
#endif

  if(nrestart==0)then
     if(cosmo)then
        ! Get cosmological parameters from input files
        call init_cosmo
     else
        ! Get parameters from input files
        if(initfile(levelmin).ne.' '.and.filetype.eq.'grafic')then
           call init_file
        endif
        t=0.0
        aexp=1.0
     end if
  end if

  if(cosmo)then

     ! Allocate look-up tables
     n_frw=1000
     allocate(aexp_frw(0:n_frw),hexp_frw(0:n_frw))
     allocate(tau_frw(0:n_frw),t_frw(0:n_frw))

     ! Compute Friedman model look up table
     if(myid==1)write(*,*)'Computing Friedman model'
     call friedman(dble(omega_m),dble(omega_l),dble(omega_k), &
          & 1.d-6,dble(aexp_ini), &
          & aexp_frw,hexp_frw,tau_frw,t_frw,n_frw,dble(w0),dble(wa))

     ! Compute initial conformal time                                    
     ! Find neighboring expansion factors                                  
     i=1                                                                   
     do while(aexp_frw(i)>aexp.and.i<n_frw)                                
        i=i+1                                                              
     end do                                                                
     ! Interploate time                                                    
     if(nrestart==0)then                                                   
        t=tau_frw(i)*(aexp-aexp_frw(i-1))/(aexp_frw(i)-aexp_frw(i-1))+ &   
             & tau_frw(i-1)*(aexp-aexp_frw(i))/(aexp_frw(i-1)-aexp_frw(i)) 
        aexp=aexp_frw(i)*(t-tau_frw(i-1))/(tau_frw(i)-tau_frw(i-1))+ &     
             & aexp_frw(i-1)*(t-tau_frw(i))/(tau_frw(i-1)-tau_frw(i))      
        hexp=hexp_frw(i)*(t-tau_frw(i-1))/(tau_frw(i)-tau_frw(i-1))+ &     
             & hexp_frw(i-1)*(t-tau_frw(i))/(tau_frw(i-1)-tau_frw(i))      
     end if                                                                
     ! Use the stored proper-time endpoint for the first resumed stellar
     ! source interval. Older checkpoints still use the FRW reconstruction.
     if(.not.proper_time_from_restart)then
        texp=t_frw(i)*(t-tau_frw(i-1))/(tau_frw(i)-tau_frw(i-1))+ &
             t_frw(i-1)*(t-tau_frw(i))/(tau_frw(i-1)-tau_frw(i))
     endif
  else                                                                     
     texp=t                                                                
  end if                                                                   

  ! Initialize cooling model
#ifdef GRACKLE_NEQ
  if(cooling_method=='grackle_neq')then
     if(cosmo)then
        ! Keep the same effective reionization redshift used by the tabulated
        ! Grackle/RAMSes path, and pass it into the local-API NEQ solver.
        z_reion=min(1.d0/(1.1d0*aexp_ini)-1.d0,z_reion)
        if(nrestart==0)T2_start=1.356d-2/aexp_ini**2
     endif
     call initialize_grackle_neq_runtime
  endif
#endif

#ifdef grackle
  if(myid==1)write(*,*)'Grackle: Computing cooling model'
  INQUIRE(FILE=grackle_data_file,EXIST=file_exists) 
  if(.not.file_exists) then 
     if(myid==1) write(*,*) TRIM(grackle_data_file)," not found"
     call clean_stop
  endif
  UVbackground = grackle_UVbackground
  if(cosmo) then
     grackle_comoving_coordinates = 1
     a_value = aexp
     ! Reonization redshift has to be later than starting redshift
     z_reion=min(1./(1.1*aexp_ini)-1.,z_reion)
     ! Turn on UV background only after z_reion
     if(1.D0/aexp-1.D0.lt.z_reion) then
        UVbackground = 1
        grackle_UVbackground_on = .true.
     else
        UVbackground = 0
        grackle_UVbackground_on = .false.
     endif
     ! Approximate initial temperature
     T2_start=1.356d-2/aexp_ini**2
     if(nrestart==0)then
        if(myid==1)write(*,*)'Starting with T/mu (K) = ',T2_start
     end if
  endif
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  density_units=scale_d
  length_units=scale_l
  time_units=scale_t
  velocity_units=scale_v
  ! Initialize the Grackle data
   iresult = initialize_grackle(                                &
     &     grackle_comoving_coordinates,                        &
     &     density_units, length_units,                         &
     &     time_units, velocity_units,                          &
     &     a_units, a_value,                                    &
     &     use_grackle, grackle_with_radiative_cooling,         &
     &     TRIM(grackle_data_file),                             &
     &     grackle_primordial_chemistry, grackle_metal_cooling, &
     &     UVbackground, grackle_h2_on_dust,            &
     &     grackle_cmb_temperature_floor, gamma) 
#else
  if(cooling.and..not.(neq_chem.or.rt).and.cooling_method/='grackle_neq')then
     if(myid==1)write(*,*)'Computing cooling model'
     call flush(6)
#ifndef WITHOUTMPI
     ! Diagnostic: verify all ranks reach cooling model
     call MPI_BARRIER(MPI_COMM_WORLD,info_diag)
     if(myid==1)write(*,*)'Diagnostic: all ranks at cooling model barrier'
     call flush(6)
#endif
     Nmodel=-1
     if(.not. haardt_madau)then
        Nmodel=2
     endif
     if(cosmo)then
        ! Reonization redshift has to be later than starting redshift
        z_reion=min(1./(1.1*aexp_ini)-1.,z_reion)
        call set_model(Nmodel,dble(J21*1d-21),-1.0d0,dble(a_spec),-1.0d0,dble(z_reion), &
             & -1,2, &
             & dble(h0/100.),dble(omega_b),dble(omega_m),dble(omega_l), &
             & dble(aexp_ini),T2_sim)
        T2_start=T2_sim
        if(nrestart==0)then
           if(myid==1)write(*,*)'Starting with T/mu (K) = ',T2_start
        end if
     else
        call set_model(Nmodel,dble(J21*1d-21),-1.0d0,dble(a_spec),-1.0d0,dble(z_reion), &
             & -1,2, &
             & dble(70./100.),dble(0.04),dble(0.3),dble(0.7), &
             & dble(aexp_ini),T2_sim)
        ! J21=0 otherwise leaves a residual UV/electron floor. The admitted
        ! isolated dust comparison uses SNRT radiation, not that background.
        if(dust_mass_enabled.and.trim(dust_cooling)/='none')then
           J0min=0d0
           J0min_ref=0d0
        endif
     endif
  end if
#endif
#ifdef RT
  if(neq_chem.or.rt) then
     if(myid==1)write(*,*)'Computing thermochemistry model'
     Nmodel=-1
     if(.not. haardt_madau)then
        Nmodel=2
     endif
     if(cosmo)then
        ! Reonization redshift has to be later than starting redshift
        z_reion=min(1./(1.1*aexp_ini)-1.,z_reion)
        call rt_set_model(Nmodel,dble(J21*1d-21),-1.0d0,dble(a_spec),-1.0d0,dble(z_reion), &
             & -1,2, &
             & dble(h0/100.),dble(omega_b),dble(omega_m),dble(omega_l), &
             & dble(aexp_ini),T2_sim)
        T2_start=T2_sim
        if(nrestart==0)then
           if(myid==1)write(*,*)'Starting with T/mu (K) = ',T2_start
        end if
     else
        call rt_set_model(Nmodel,dble(J21*1d-21),-1.0d0,dble(a_spec),-1.0d0,dble(z_reion), &
             & -1,2, &
             & dble(70./100.),dble(0.04),dble(0.3),dble(0.7), &
             & dble(aexp_ini),T2_sim)
     endif
  end if
#endif

end subroutine init_time

subroutine init_file
  use amr_commons
  use hydro_commons
  use pm_commons
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'  
#endif
  !------------------------------------------------------
  ! Read geometrical parameters in the initial condition files.
  ! Initial conditions are supposed to be made by 
  ! Bertschinger's grafic version 2.0 code.
  !------------------------------------------------------
  integer:: ilevel,nx_loc,ny_loc,nz_loc
  real(sp)::dxini0,xoff10,xoff20,xoff30,astart0,omega_m0,omega_l0,h00
  character(LEN=80)::filename
  logical::ok
  integer,parameter::tag=1116
  integer::dummy_io,info2
  
  if(verbose)write(*,*)'Entering init_file'

  ! Reading initial conditions parameters only


  nlevelmax_part=levelmin-1
  do ilevel=levelmin,nlevelmax
     if(initfile(ilevel).ne.' ')then
        filename=TRIM(initfile(ilevel))//'/ic_d'

        ! Wait for the token
#ifndef WITHOUTMPI
        if(IOGROUPSIZE>0) then
           if (mod(myid-1,IOGROUPSIZE)/=0) then
              call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tag,&
                   & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
           end if
        endif
#endif
        INQUIRE(file=filename,exist=ok)
        if(.not.ok .and. use_fdm .and. .not.hydro)then
           filename=TRIM(initfile(ilevel))//'/ic_deltac'
           INQUIRE(file=filename,exist=ok)
           if(.not.ok)then
              filename=TRIM(initfile(ilevel))//'/ic_velcx'
              INQUIRE(file=filename,exist=ok)
           end if
        end if
        if(.not.ok)then
           if(myid==1)then
              write(*,*)'File '//TRIM(filename)//' does not exist'
           end if
           call clean_stop
        end if
        open(10,file=filename,form='unformatted')
        if(myid==1)write(*,*)'Reading file '//TRIM(filename)
        rewind 10
        read(10)n1(ilevel),n2(ilevel),n3(ilevel),dxini0 &
             & ,xoff10,xoff20,xoff30 &
             & ,astart0,omega_m0,omega_l0,h00
        close(10)

        ! Send the token
#ifndef WITHOUTMPI
        if(IOGROUPSIZE>0) then
           if(mod(myid,IOGROUPSIZE)/=0 .and.(myid.lt.ncpu))then
              dummy_io=1
              call MPI_SEND(dummy_io,1,MPI_INTEGER,myid-1+1,tag, &
                   & MPI_COMM_WORLD,info2)
           end if
        endif
#endif
        


        dxini(ilevel)=dxini0
        xoff1(ilevel)=xoff10
        xoff2(ilevel)=xoff20
        xoff3(ilevel)=xoff30
        nlevelmax_part=nlevelmax_part+1
     endif
  end do


  ! Check compatibility with run parameters
  nx_loc=icoarse_max-icoarse_min+1
  ny_loc=jcoarse_max-jcoarse_min+1
  nz_loc=kcoarse_max-kcoarse_min+1
  if(         nx_loc.ne.n1(levelmin)/2**levelmin &
       & .or. ny_loc.ne.n2(levelmin)/2**levelmin &
       & .or. nz_loc.ne.n3(levelmin)/2**levelmin) then 
     write(*,*)'coarser grid is not compatible with initial conditions file'
     write(*,*)'Found    n1=',n1(levelmin),&
          &            ' n2=',n2(levelmin),&
          &            ' n3=',n3(levelmin)
     write(*,*)'Expected n1=',nx_loc*2**levelmin &
          &           ,' n2=',ny_loc*2**levelmin &
          &           ,' n3=',nz_loc*2**levelmin
     call clean_stop
  end if

  ! Write initial conditions parameters
  if(myid==1)then
     do ilevel=levelmin,nlevelmax_part
        write(*,'(" Initial conditions for level =",I4)')ilevel
        write(*,'(" n1=",I4," n2=",I4," n3=",I4)') &
             & n1(ilevel),&
             & n2(ilevel),&
             & n3(ilevel)
        write(*,'(" dx=",1pe10.3)')dxini(ilevel)
        write(*,'(" xoff=",1pe10.3," yoff=",1pe10.3," zoff=",&
             & 1pe10.3)') &
             & xoff1(ilevel),&
             & xoff2(ilevel),&
             & xoff3(ilevel)
     end do
  end if

end subroutine init_file


subroutine init_cosmo
  use amr_commons
  use hydro_commons
  use pm_commons
  use gadgetreadfilemod
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'  
#endif
  !------------------------------------------------------
  ! Read cosmological and geometrical parameters
  ! in the initial condition files.
  ! Initial conditions are supposed to be made by 
  ! Bertschinger's grafic version 2.0 code.
  !------------------------------------------------------
  integer:: ilevel
  real(sp)::dxini0,xoff10,xoff20,xoff30,astart0,omega_m0,omega_l0,h00
  real(sp)::omega_b0
  integer::ios_hdr
  character(LEN=80)::filename
  character(LEN=5)::nchar
  logical::ok,has_omega_b_header
  TYPE(gadgetheadertype) :: gadgetheader
  integer::i
  integer,parameter::tag=1117
  integer::dummy_io,info2
  real(kind=8)::f_de  ! CPL dark energy density ratio (external function)
  real(kind=8)::de_matfac  ! CDM density correction rho_c(a)a^3/rho_c0 (RVM; else 1)

  if(verbose)write(*,*)'Entering init_cosmo'

  if(initfile(levelmin)==' ')then
     write(*,*)'You need to specifiy at least one level of initial condition'
     call clean_stop
  end if

  SELECT CASE (filetype)
  case ('grafic', 'ascii')
     ! Reading initial conditions parameters only
     aexp=2.0
     nlevelmax_part=levelmin-1
     do ilevel=levelmin,nlevelmax
        if(initfile(ilevel).ne.' ')then
           if(multiple)then
              call title(myid,nchar)
              filename=TRIM(initfile(ilevel))//'/dir_deltab/ic_deltab.'//TRIM(nchar)
           else
              filename=TRIM(initfile(ilevel))//'/ic_deltab'
           endif
 
           ! Wait for the token          
#ifndef WITHOUTMPI
           if(IOGROUPSIZE>0) then
              if (mod(myid-1,IOGROUPSIZE)/=0) then
                 call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tag,&
                      & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
              end if
           endif
#endif
           

           INQUIRE(file=filename,exist=ok)
           if(.not.ok .and. .not.multiple .and. use_fdm .and. .not.hydro)then
              filename=TRIM(initfile(ilevel))//'/ic_deltac'
              INQUIRE(file=filename,exist=ok)
              if(.not.ok)then
                 filename=TRIM(initfile(ilevel))//'/ic_velcx'
                 INQUIRE(file=filename,exist=ok)
              end if
           end if
           if(.not.ok)then
              if(myid==1)then
                 write(*,*)'File '//TRIM(filename)//' does not exist'
              end if
              call clean_stop
           end if
           open(10,file=filename,form='unformatted')
           if(myid==1)write(*,*)'Reading file '//TRIM(filename)
           rewind 10
           ! grafic v2 header carries 11 values. An IC pipeline that appends
           ! omega_b writes a 12th float. Try the extended read first and fall
           ! back to the legacy 11-value header, marking omega_b0 as absent.
           ! GRAFIC_BARYON_READ_BEGIN
           read(10,iostat=ios_hdr)n1(ilevel),n2(ilevel),n3(ilevel),dxini0 &
                & ,xoff10,xoff20,xoff30 &
                & ,astart0,omega_m0,omega_l0,h00,omega_b0
           has_omega_b_header=ios_hdr==0
           if(ios_hdr/=0)then
              rewind 10
              read(10)n1(ilevel),n2(ilevel),n3(ilevel),dxini0 &
                   & ,xoff10,xoff20,xoff30 &
                   & ,astart0,omega_m0,omega_l0,h00
              omega_b0=-1.0_sp
           end if
           ! GRAFIC_BARYON_READ_END
           close(10)

           ! Send the token
#ifndef WITHOUTMPI
           if(IOGROUPSIZE>0) then
              if(mod(myid,IOGROUPSIZE)/=0 .and.(myid.lt.ncpu))then
                 dummy_io=1
                 call MPI_SEND(dummy_io,1,MPI_INTEGER,myid-1+1,tag, &
                      & MPI_COMM_WORLD,info2)
              end if
           endif
#endif


           dxini(ilevel)=dxini0
           xoff1(ilevel)=xoff10
           xoff2(ilevel)=xoff20
           xoff3(ilevel)=xoff30
           astart(ilevel)=astart0
           omega_m=omega_m0
           omega_l=omega_l0
!jhshin1    we consistenly use omega_b=0.047
!           if(hydro)omega_b=0.045
!          Legacy hardcode removed: the namelist value now wins. The 0.047
!          legacy default applies only when omega_b is unset (<=0), preserving
!          reproducibility of earlier runs that relied on the old default.
           if(hydro .and. omega_b<=0.0d0) omega_b=0.047d0
           ! --- IC / namelist omega_b consistency (grafic extended header) ---
           ! omega_b carries the cosmological baryon fraction. Only hydro
           ! splits gas and particle mass; one-fluid DMO uses total matter.
           ! Reject a namelist/header mismatch before initializing particles.
           ! GRAFIC_BARYON_HEADER_BEGIN
           if(has_omega_b_header)then
              if(.not.ieee_is_finite(omega_b0).or.omega_b0<0.0_sp.or. &
                   & omega_b0>omega_m0.or..not.ieee_is_finite(omega_b).or. &
                   & omega_b<0.0d0.or.omega_b>omega_m)then
                 if(myid==1)write(*,*)'FATAL: invalid omega_b in IC or namelist.'
                 call clean_stop
              end if
              if(abs(dble(omega_b0)-omega_b)>1.0d-4)then
                 if(myid==1)then
                    write(*,*)'==================================================='
                    write(*,*)'FATAL: omega_b mismatch between IC and namelist.'
                    write(*,'(A,F12.6)')'   IC header (ic_deltab) omega_b =',omega_b0
                    write(*,'(A,F12.6)')'   namelist            omega_b =',omega_b
                    write(*,*)'   Set the namelist omega_b to the IC value,'
                    write(*,*)'   or rebuild the IC for this omega_b.'
                    write(*,*)'==================================================='
                 end if
                 call clean_stop
              else
                 if(myid==1)write(*,'(A,F10.6)') &
                    & ' IC/namelist omega_b consistent:',omega_b
              end if
           else
              if(myid==1)write(*,*)'WARNING: IC header carries no omega_b '// &
                 & '(legacy grafic); using namelist omega_b'
           end if
           ! GRAFIC_BARYON_HEADER_END
!jhshin1
           !!!if(hydro)omega_b=0.999999*omega_m
           h0=h00
           aexp=MIN(aexp,astart(ilevel))
           nlevelmax_part=nlevelmax_part+1
           ! Compute SPH equivalent mass (initial gas mass resolution)
           mass_sph=omega_b/omega_m*0.5d0**(ndim*ilevel)
           
        endif
     end do

     ! Compute initial expansion factor
     if(aexp_ini.lt.1.0)then
        aexp=aexp_ini
     else
        aexp_ini=aexp
     endif
     
     ! Check compatibility with run parameters
     if(.not. multiple) then
        if(         nx.ne.n1(levelmin)/2**levelmin &
             & .or. ny.ne.n2(levelmin)/2**levelmin &
             & .or. nz.ne.n3(levelmin)/2**levelmin) then 
           write(*,*)'coarser grid is not compatible with initial conditions file'
           write(*,*)'Found    n1=',n1(levelmin),&
                &            ' n2=',n2(levelmin),&
                &            ' n3=',n3(levelmin)
           write(*,*)'Expected n1=',nx*2**levelmin &
                &           ,' n2=',ny*2**levelmin &
                &           ,' n3=',nz*2**levelmin
           call clean_stop
        endif
     end if
     
     ! Compute box length in the initial conditions in units of h-1 Mpc
     boxlen_ini=dble(nx)*2**levelmin*dxini(levelmin)*(h0/100.)
     
  CASE ('gadget')
     if (verbose) write(*,*)'Reading in gadget format from '//TRIM(initfile(levelmin))
     call gadgetreadheader(TRIM(initfile(levelmin)), 0, gadgetheader, ok)
     if(.not.ok) call clean_stop
     do i=1,6
        if (i .ne. 2 .and. i .ne. 3) then
           if (gadgetheader%nparttotal(i) .ne. 0) then
              write(*,*) 'Unsupported Gadget particle type in bin ', i
              call clean_stop
           endif
        endif
     enddo
     if (gadgetheader%mass(2) == 0) then
        write(*,*) 'Per-particle Gadget masses are not supported for type 1'
        call clean_stop
     endif
     if (gadgetheader%nparttotal(3) .ne. 0 .and. gadgetheader%mass(3) == 0) then
        write(*,*) 'Per-particle Gadget masses are not supported for type 2'
        call clean_stop
     endif
     omega_m = gadgetheader%omega0
     omega_l = gadgetheader%omegalambda
     h0 = gadgetheader%hubbleparam * 100.d0
     boxlen_ini = gadgetheader%boxsize
     aexp = gadgetheader%time
     aexp_ini = aexp
     ! Compute SPH equivalent mass (initial gas mass resolution)
     mass_sph=omega_b/omega_m*0.5d0**(ndim*levelmin)
     nlevelmax_part = levelmin
     astart(levelmin) = aexp
     xoff1(levelmin)=0
     xoff2(levelmin)=0
     xoff3(levelmin)=0
     dxini(levelmin) = boxlen_ini/(nx*2**levelmin*(h0/100.0))

  CASE DEFAULT
     write(*,*) 'Unsupported input format '//filetype
     call clean_stop
  END SELECT

  ! Write cosmological parameters
  if(myid==1)then
     write(*,'(" Cosmological parameters:")')
     write(*,'(" aexp=",1pe10.3," H0=",1pe10.3," km s-1 Mpc-1")')aexp,h0
     write(*,'(" omega_m=",F7.3," omega_l=",F7.3)')omega_m,omega_l
     write(*,'(" box size=",1pe10.3," h-1 Mpc")')boxlen_ini
     if(w0 /= -1.0D0 .or. wa /= 0.0D0) then
        write(*,'(" CPL Dark Energy: w0=",F7.3," wa=",F7.3," cs2_de=",1pe10.3)')w0,wa,cs2_de
     end if
  end if
  omega_k=1.d0-omega_l-omega_m
           
  ! Compute linear scaling factor between aexp and astart(ilevel)
  do ilevel=levelmin,nlevelmax_part
     dfact(ilevel)=d1a(aexp)/d1a(astart(ilevel))
     vfact(ilevel)=astart(ilevel)*fpeebl(astart(ilevel)) & ! Same scale factor as in grafic1
          & *sqrt(omega_m*de_matfac(astart(ilevel))/astart(ilevel)+omega_l*f_de(astart(ilevel),w0,wa)*astart(ilevel)*astart(ilevel)+omega_k) &
          & /astart(ilevel)*h0
  end do

  ! Write initial conditions parameters
  do ilevel=levelmin,nlevelmax_part
     if(myid==1)then
        write(*,'(" Initial conditions for level =",I4)')ilevel
        write(*,'(" dx=",1pe10.3," h-1 Mpc")')dxini(ilevel)*h0/100.
     endif
     if(.not.multiple)then
        if(myid==1)then
           write(*,'(" n1=",I4," n2=",I4," n3=",I4)') &
                & n1(ilevel),&
                & n2(ilevel),&
                & n3(ilevel)
           write(*,'(" xoff=",1pe10.3," yoff=",1pe10.3," zoff=",&
                & 1pe10.3," h-1 Mpc")') &
                & xoff1(ilevel)*h0/100.,&
                & xoff2(ilevel)*h0/100.,&
                & xoff3(ilevel)*h0/100.
        endif
     else
        write(*,'(" myid=",I4," n1=",I4," n2=",I4," n3=",I4)') &
             & myid,n1(ilevel),n2(ilevel),n3(ilevel)
        write(*,'(" myid=",I4," xoff=",1pe10.3," yoff=",1pe10.3," zoff=",&
             & 1pe10.3," h-1 Mpc")') &
             & myid,xoff1(ilevel)*h0/100.,&
             & xoff2(ilevel)*h0/100.,&
             & xoff3(ilevel)*h0/100.
     endif
  end do

  ! Scale displacement in Mpc to code velocity (v=dx/dtau)
  ! in coarse cell units per conformal time
  vfact(1)=aexp*fpeebl(aexp)*sqrt(omega_m*de_matfac(aexp)/aexp+omega_l*f_de(aexp,w0,wa)*aexp*aexp+omega_k)
  ! This scale factor is different from vfact in grafic by h0/aexp

contains

  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  function fy(a)
    implicit none
    !      Computes the integrand
    real(dp)::fy
    real(dp)::y,a
    real(dp)::f_de, de_matfac

    y=omega_m*de_matfac(a)/a + omega_k + omega_l*f_de(a,w0,wa)*a*a
    fy=1.d0/y**1.5d0

    return
  end function fy
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  function d1a(a)
    implicit none
    real(dp)::d1a
    !     Computes the linear growing mode D1 in a Friedmann-Robertson-Walker
    !     universe. See Peebles LSSU sections 11 and 14.
    real(dp)::a,y12,y,eps
    real(dp)::f_de, de_matfac

    eps=1.0d-6
    if(a .le. 0.0d0)then
       write(*,*)'a=',a
       call clean_stop
    end if
    y=omega_m*de_matfac(a)/a + omega_k + omega_l*f_de(a,w0,wa)*a*a
    if(y .lt. 0.0D0)then
       write(*,*)'y=',y
       call clean_stop
    end if
    y12=y**0.5d0
    d1a=y12/a*rombint(eps,a,eps)

    return
  end function d1a
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
!!$  function ad1(d1)
!!$    implicit none
!!$    real(dp)::ad1
!!$    real(dp)::a,d1,da
!!$    integer::niter
!!$    ! Inverts the relation d1(a) given by function d1a(a) using 
!!$    ! Newton-Raphson.
!!$    if (d1.eq.0.0) stop 'ad1 undefined for d1=0!'
!!$    ! Initial guess for Newton-Raphson iteration, good for Omega near 1.
!!$    a=1.e-7
!!$    niter=0
!!$10  niter=niter+1
!!$    da=(d1/d1a(a)-1.d0)/fpeebl(a)*a
!!$    a=a+da
!!$    if (abs(da).gt.1.0e-8.and.niter.lt.10) go to 10
!!$    ad1=a
!!$    return
!!$  end function ad1
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  function fpeebl(a)
    use scalar_de_commons, only: sde_active, sde_w_of_a
    implicit none
    real(dp) :: fpeebl,a
    !     Computes the growth factor f=d\log D1/d\log a.
    real(dp) :: fact,y,eps
    real(dp) :: f_de, de_matfac
    real(dp) :: wa_eff, dyda

    eps=1.0d-6
    y=omega_m*de_matfac(a)/a + omega_k + omega_l*f_de(a,w0,wa)*a*a
    fact=rombint(eps,a,eps)
    if(sde_active()) then
       wa_eff = sde_w_of_a(a)
    else
       wa_eff = w0 + wa*(1.d0-a)
    end if
    dyda = -omega_m*de_matfac(a)/a + omega_l*a*a*f_de(a,w0,wa)*(-1.d0-3.d0*wa_eff)
    fpeebl = 0.5d0*dyda/y - 1.d0 + a*fy(a)/fact
    return
  end function fpeebl
  !cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
  function rombint(a,b,tol)
    implicit none
    real(dp)::rombint
    !
    !     Rombint returns the integral from a to b of f(x)dx using Romberg 
    !     integration. The method converges provided that f(x) is continuous 
    !     in (a,b). The function f must be double precision and must be 
    !     declared external in the calling routine.  
    !     tol indicates the desired relative accuracy in the integral.
    !
    integer::maxiter=16,maxj=5
    real(dp),dimension(100):: g
    real(dp)::a,b,tol,fourj
    real(dp)::h,error,gmax,g0,g1
    integer::nint,i,j,k,jmax

    h=0.5d0*(b-a)
    gmax=h*(fy(a)+fy(b))
    g(1)=gmax
    nint=1
    error=1.0d20
    i=0
10  i=i+1
    if(.not.  (i>maxiter.or.(i>5.and.abs(error)<tol)))then
       !	Calculate next trapezoidal rule approximation to integral.
       
       g0=0.0d0
       do k=1,nint
          g0=g0+fy(a+(k+k-1)*h)
       end do
       g0=0.5d0*g(1)+h*g0
       h=0.5d0*h
       nint=nint+nint
       jmax=min(i,maxj)
       fourj=1.0d0
       
       do j=1,jmax
          ! Use Richardson extrapolation.
          fourj=4.0d0*fourj
          g1=g0+(g0-g(j))/(fourj-1.0d0)
          g(j)=g0
          g0=g1
       enddo
       if (abs(g0).gt.tol) then
          error=1.0d0-gmax/g0
       else
          error=gmax
       end if
       gmax=g0
       g(jmax+1)=g0
       go to 10
    end if
    rombint=g0
    if (i>maxiter.and.abs(error)>tol) &
         &    write(*,*) 'Rombint failed to converge; integral, error=', &
         &    rombint,error
    return
  end function rombint
     
end subroutine init_cosmo

subroutine friedman(O_mat_0,O_vac_0,O_k_0,alpha,axp_min, &
     & axp_out,hexp_out,tau_out,t_out,ntable,w0_in,wa_in)
  use amr_parameters
  implicit none
  integer::ntable
  real(kind=8)::O_mat_0, O_vac_0, O_k_0
  real(kind=8)::alpha,axp_min
  real(kind=8)::w0_in, wa_in
  real(dp),dimension(0:ntable)::axp_out,hexp_out,tau_out,t_out
  ! ######################################################!
  ! This subroutine assumes that axp = 1 at z = 0 (today) !
  ! and that t and tau = 0 at z = 0 (today).              !
  ! axp is the expansion factor, hexp the Hubble constant !
  ! defined as hexp=1/axp*daxp/dtau, tau the conformal    !
  ! time, and t the look-back time, both in unit of 1/H0. !
  ! alpha is the required accuracy and axp_min is the     !
  ! starting expansion factor of the look-up table.       !
  ! ntable is the required size of the look-up table.     !
  ! ######################################################!
  real(kind=8)::axp_tau, axp_t
  real(kind=8)::axp_tau_pre, axp_t_pre
  real(kind=8)::dadtau, dadt
  real(kind=8)::dtau,dt
  real(kind=8)::tau,t
  integer::nstep,nout,nskip

  if( (O_mat_0+O_vac_0+O_k_0) .ne. 1.0D0 )then
     write(*,*)'Error: non-physical cosmological constants'
     write(*,*)'O_mat_0,O_vac_0,O_k_0=',O_mat_0,O_vac_0,O_k_0
     write(*,*)'The sum must be equal to 1.0, but '
     write(*,*)'O_mat_0+O_vac_0+O_k_0=',O_mat_0+O_vac_0+O_k_0
     call clean_stop
  end if

  axp_tau = 1.0D0
  axp_t = 1.0D0
  tau = 0.0D0
  t = 0.0D0
  nstep = 0
  
  do while ( (axp_tau .ge. axp_min) .or. (axp_t .ge. axp_min) ) 
     
     nstep = nstep + 1
     dtau = alpha * axp_tau / dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)
     axp_tau_pre = axp_tau - dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dtau/2.d0
     axp_tau = axp_tau - dadtau(axp_tau_pre,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dtau
     tau = tau - dtau
     
     dt = alpha * axp_t / dadt(axp_t,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)
     axp_t_pre = axp_t - dadt(axp_t,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dt/2.d0
     axp_t = axp_t - dadt(axp_t_pre,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dt
     t = t - dt
     
  end do

!  write(*,666)-t
  666 format(' Age of the Universe (in unit of 1/H0)=',1pe10.3)

  nskip=nstep/ntable
  
  axp_t = 1.d0
  t = 0.d0
  axp_tau = 1.d0
  tau = 0.d0
  nstep = 0
  nout=0
  t_out(nout)=t
  tau_out(nout)=tau
  axp_out(nout)=axp_tau
  hexp_out(nout)=dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)/axp_tau

  do while ( (axp_tau .ge. axp_min) .or. (axp_t .ge. axp_min) ) 
     
     nstep = nstep + 1
     dtau = alpha * axp_tau / dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)
     axp_tau_pre = axp_tau - dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dtau/2.d0
     axp_tau = axp_tau - dadtau(axp_tau_pre,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dtau
     tau = tau - dtau

     dt = alpha * axp_t / dadt(axp_t,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)
     axp_t_pre = axp_t - dadt(axp_t,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dt/2.d0
     axp_t = axp_t - dadt(axp_t_pre,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)*dt
     t = t - dt
     
     if(mod(nstep,nskip)==0)then
        nout=nout+1
        t_out(nout)=t
        tau_out(nout)=tau
        axp_out(nout)=axp_tau
        hexp_out(nout)=dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)/axp_tau
     end if

  end do
  t_out(ntable)=t
  tau_out(ntable)=tau
  axp_out(ntable)=axp_tau
  hexp_out(ntable)=dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)/axp_tau

end subroutine friedman

function dadtau(axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)
  use amr_parameters, only: dp, use_ede, omega_ede, z_ede, w_ede
  real(kind=8)::dadtau,axp_tau,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in
  real(kind=8)::f_de, de_matfac, ede_term
  real(kind=8)::a_c_ede, pw_ede, e2std_c_ede
  dadtau = axp_tau*axp_tau*axp_tau *  &
       &   ( O_mat_0 * de_matfac(axp_tau) + &
       &     O_vac_0 * axp_tau*axp_tau*axp_tau * f_de(axp_tau,w0_in,wa_in) + &
       &     O_k_0   * axp_tau )
  ! Early Dark Energy (Poulin+19 fluid form): rho_EDE constant before
  ! a_c=1/(1+z_ede), dilutes as a^{-3(1+w_ede)} after. Normalisation:
  ! rho_EDE(a_c) = omega_ede * rho_std(a_c), i.e. omega_ede is the EDE
  ! fraction of the standard (m+DE+k) density at the injection epoch.
  ! ede_term = rho_EDE(a)/rho_crit0; (da/dtau)^2 needs a^6 * ede_term.
  if(use_ede .and. omega_ede > 0d0) then
     a_c_ede = 1d0 / (1d0 + z_ede)
     pw_ede = 3d0 * (1d0 + w_ede)
     e2std_c_ede = O_mat_0/a_c_ede**3 + O_vac_0*f_de(a_c_ede,w0_in,wa_in) &
          &      + O_k_0/a_c_ede**2
     ede_term = omega_ede * e2std_c_ede * 2d0/(1d0 + (axp_tau/a_c_ede)**pw_ede)
     dadtau = dadtau + axp_tau**6 * ede_term
  end if
  dadtau = sqrt(dadtau)
  return
end function dadtau

function dadt(axp_t,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in)
  use amr_parameters, only: dp, use_ede, omega_ede, z_ede, w_ede
  real(kind=8)::dadt,axp_t,O_mat_0,O_vac_0,O_k_0,w0_in,wa_in
  real(kind=8)::f_de, de_matfac, ede_term
  real(kind=8)::a_c_ede, pw_ede, e2std_c_ede
  dadt   = (1.0D0/axp_t)* &
       &   ( O_mat_0 * de_matfac(axp_t) + &
       &     O_vac_0 * axp_t*axp_t*axp_t * f_de(axp_t,w0_in,wa_in) + &
       &     O_k_0   * axp_t )
  ! Early Dark Energy (Poulin+19 fluid form), same convention as dadtau:
  ! ede_term = rho_EDE(a)/rho_crit0; (da/dt)^2 needs a^2 * ede_term.
  if(use_ede .and. omega_ede > 0d0) then
     a_c_ede = 1d0 / (1d0 + z_ede)
     pw_ede = 3d0 * (1d0 + w_ede)
     e2std_c_ede = O_mat_0/a_c_ede**3 + O_vac_0*f_de(a_c_ede,w0_in,wa_in) &
          &      + O_k_0/a_c_ede**2
     ede_term = omega_ede * e2std_c_ede * 2d0/(1d0 + (axp_t/a_c_ede)**pw_ede)
     dadt = dadt + axp_t*axp_t * ede_term
  end if
  dadt = sqrt(dadt)
  return
end function dadt

function f_de(a, w0_in, wa_in)
  ! Dark energy density ratio rho_de(a)/rho_de(1).
  ! CPL:  a^{-3(1+w0+wa)} * exp(-3*wa*(1-a));  LCDM (w0=-1,wa=0) => 1.
  ! Generalized Chaplygin gas: [A_s + (1-A_s) a^{-3(1+alpha)}]^{1/(1+alpha)}.
  ! Running vacuum: rho_Lambda(a)/rho_Lambda0 with vacuum-CDM exchange,
  !   f_de = 1 + nu/(1-nu) * (Om/Ol) * (a^{-3(1-nu)} - 1).
  use amr_parameters, only: dp, omega_m, omega_l, &
       & use_chaplygin, chaplygin_As, chaplygin_alpha, use_rvm, rvm_nu
  use scalar_de_commons, only: sde_active, sde_fde_of_a
  real(kind=8) :: f_de, a, w0_in, wa_in
  real(kind=8) :: opa
  if (sde_active()) then
     f_de = sde_fde_of_a(a)
  else if (use_chaplygin) then
     opa = 1.0d0 + chaplygin_alpha
     f_de = (chaplygin_As + (1.0d0-chaplygin_As)*a**(-3.0d0*opa))**(1.0d0/opa)
  else if (use_rvm) then
     f_de = 1.0d0 + rvm_nu/(1.0d0-rvm_nu)*(omega_m/omega_l) &
          & *(a**(-3.0d0*(1.0d0-rvm_nu)) - 1.0d0)
  else if (wa_in == 0.0D0 .and. w0_in == -1.0D0) then
     f_de = 1.0D0
  else if (wa_in == 0.0D0) then
     f_de = a**(-3.0D0*(1.0D0+w0_in))
  else
     f_de = a**(-3.0D0*(1.0D0+w0_in+wa_in)) * exp(-3.0D0*wa_in*(1.0D0-a))
  end if
end function f_de

function de_matfac(a)
  ! Cold-dark-matter density correction rho_c(a)*a^3/rho_c0 for models that
  ! couple the CDM to the dark sector. Running vacuum dilutes the CDM as
  ! rho_c ~ a^{-3(1-nu)}, so the factor is a^{3 nu}. Every uncoupled model
  ! returns 1, which leaves the Friedmann matter term bit-for-bit unchanged.
  use amr_parameters, only: dp, use_rvm, rvm_nu, use_coupled_de, &
       & use_quintessence
  use scalar_de_commons, only: sde_dmcorr_of_a
  real(kind=8) :: de_matfac, a
  if (use_coupled_de .and. use_quintessence) then
     de_matfac = sde_dmcorr_of_a(a)
  else if (use_rvm) then
     de_matfac = a**(3.0d0*rvm_nu)
  else
     de_matfac = 1.0d0
  end if
end function de_matfac
