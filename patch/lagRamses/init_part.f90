subroutine init_part
  use poisson_commons, only: qh_empty_pic,qh_stellar_pic,qh_fresh_sink,qh_checkpoint_restored,qumond_history_abort
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use amr_parameters, ONLY: grafic_nreaders
  use amr_commons
  use pm_commons
  use hydro_parameters, ONLY: ichem,nvar
  use clfind_commons
  use ksection
#ifdef PHASE0_STELLAR_ENRICHMENT
  use stellar_enrichment_config, only: user_source_model_requested
  use stellar_ramses_runtime, only: phase0_check_source_consensus
#endif

#ifdef RT
  use rt_parameters,only: convert_birth_times
#endif
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  !------------------------------------------------------------
  ! Allocate particle-based arrays.
  ! Read particles positions and velocities from grafic files
  !------------------------------------------------------------
  integer::npart2,ndim2,ncpu2,ptype_layout_status,initial_part_count
  integer::ipart,jpart,ipart_old,ilevel,idim
  integer::i,igrid,ncache,ngrid,isink
  integer::ind,ix,iy,iz,ilun,info,icpu,nx_loc
  integer::i1,i2,i3,i1_min,i1_max,i2_min,i2_max,i3_min,i3_max
  integer(kind=8)::byte_pos,hdr_bytes,plane_bytes
  integer::buf_count,indglob,npart_new,nDMloc,grafic_io_group_size
  integer::ii1lo,ii1hi,ii2lo,ii2hi
  logical::particle_outside_file
  integer(kind=8)::bimond_nonbaryon_loc,bimond_nonbaryon_all
  integer(kind=8)::bimond_twin_loc,bimond_twin_all
  integer::bimond_ptype,bimond_read_status
  integer,dimension(nvector)::bimond_types
  character(len=512)::bimond_ic_line
  integer(i8b)::tmp_long
  real(dp)::dx,xx1,xx2,xx3,vv1,vv2,vv3,mm1,ll1,ll2,ll3
  real(dp)::scale,dx_loc,rr,rmax,dx_min
  integer::ncode,bit_length,temp
  real(kind=8)::bscale
  real(dp),dimension(1:twotondim,1:3)::xc
  integer ,dimension(1:nvector)::ind_grid,ind_cell,cc,ii
  integer(i8b),dimension(1:ncpu)::npart_cpu,npart_all
  real(dp),allocatable,dimension(:)::xdp
  integer,allocatable,dimension(:)::isp
  integer(kind=1),allocatable,dimension(:)::isp1
  integer(i8b),allocatable,dimension(:)::isp8
  logical,allocatable,dimension(:)::nb
  real(kind=4),allocatable,dimension(:,:)::init_plane,init_plane_x
  real(kind=4),allocatable,dimension(:,:,:)::init_array,init_array_x
  integer(i8b),allocatable,dimension(:,:)::init_plane_id
  integer(i8b),allocatable,dimension(:,:,:)::init_array_id
  integer(kind=8)::plane_bytes_id
  logical::read_ids=.false.
  ! [RESIZABLE] initfile may occupy all 80 characters; leave room for the
  ! `/ic_particle_ids` suffix so project-local QA paths are not truncated
  ! into a silent read_ids=.false. fallback.
  character(LEN=256)::filename_id
  real(kind=8),dimension(1:nvector,1:3)::xx,vv,xs
  real(dp),dimension(1:nvector,1:3)::xx_dp
  integer,dimension(1:nvector)::ixx,iyy,izz
  real(qdp),dimension(1:nvector)::order
  real(kind=8),dimension(1:nvector)::mm
  real(kind=8)::dispmax=0.0,dispall
  real(dp),dimension(1:3)::skip_loc
  real(dp),dimension(1:3)::centerofmass

  integer::ibuf,tag=101,tagf=102,tagu=102
  integer::countsend,countrecv
#ifndef WITHOUTMPI
  integer,dimension(MPI_STATUS_SIZE,2*ncpu)::statuses
  integer,dimension(2*ncpu)::reqsend,reqrecv
  integer,dimension(ncpu)::sendbuf,recvbuf
  integer::ntotal_ksec,nrecv_ksec,idx_ksec
  real(dp),allocatable::sbuf_ksec(:,:),rbuf_ksec(:,:)
  integer,allocatable::dcpu_ksec(:)
#endif

  logical::error,keep_part,eof,jumped,ic_sink=.false.,read_pos=.false.,ok
  logical::has_ptype_record
  character(LEN=80)::filename,filename_x
  character(LEN=80)::fileloc
  character(LEN=20)::filetype_loc
  character(LEN=5)::nchar,ncharcpu
  integer,parameter::tagg=1109,tagg2=1110,tagg3=1111
  integer::dummy_io,info2

  integer::nsteps,nmetal,j,k,ielt
  real::xc1!,xc2,xc3,xc4,xc5,xc6,xc7,xc8,xc9,xc10,xc11,xc12,xc13,xc14,xc15,xc16
  real,allocatable,dimension(:)::yield_table_readline
  real(dp)::astarconv
  real(dp) :: scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2
  real(dp)::edp_init
  real(dp),parameter::kB_cgs=1.380649d-16, GeV_to_g=1.78266192d-24
  character(LEN=1)::a1
  character(LEN=2)::nelt_str
  character(LEN=11)::format_string
  logical::file_exist

  real(kind=4):: real_mem,real_mem_tot


  if(verbose)write(*,*)'Entering init_part'

  if(allocated(xp))then
     if(verbose)write(*,*)'Initial conditions already set'
     return
  end if

#ifdef PHASE0_STELLAR_ENRICHMENT
  if(user_source_model_requested())then
     if(trim(outformat)/='hdf5'.or.(nrestart>0.and.trim(informat)/='hdf5'))then
        if(myid==1)write(*,*) 'ERROR: selected stellar source model requires HDF5 output/restart identity'
        call MPI_Abort(MPI_COMM_WORLD,1,info)
     endif
     call phase0_check_source_consensus(info)
     if(info/=0)then
        if(myid==1)write(*,*) 'ERROR: selected stellar source inputs invalid or differ between MPI ranks'
        call MPI_Abort(MPI_COMM_WORLD,1,i)
     endif
  endif
#endif

  ! Allocate particle variables
  allocate(xp    (npartmax,ndim))
  allocate(vp    (npartmax,ndim))
  allocate(mp    (npartmax))
  allocate(nextp (npartmax))
  allocate(prevp (npartmax))
  allocate(levelp(npartmax))
  allocate(idp   (npartmax))
  allocate(ptypep(npartmax))
  ! ALLOCATE does not initialize reused heap pages.  Grafic ICs are DM unless
  ! a reader explicitly supplies another type, so establish that invariant
  ! before particle-tree communication or output touches ptypep.
  ptypep=PTYPE_DM
#ifdef OUTPUT_PARTICLE_POTENTIAL
  allocate(ptcl_phi(npartmax))
#endif
  ! Readers initialize only active slots (none in a pure FDM run).
  ! Full-array "levelp>0" scans must not find inactive dirty-heap entries:
  ! these would forge phantom particles in dumps or particle bookkeeping.
  ! The occupancy marker must be initialized for *all* IC types: native
  ! chemistry/library allocations can expose reused heap pages even in a
  ! small non-FDM stellar run. Only this integer marker is touched, not the
  ! large inactive position/velocity/chemistry arrays.
  levelp = 0
  ! Particle arrays: active particles initialized by restart/IC reader.
  ! Free-list particles get zero from mmap lazy page allocation.
  ! Skip full-array zeroing to avoid paging in ~1.7 GB.
  if(star.or.sink)then
     allocate(tp(npartmax))
     ! tp/zp: set by restart/IC reader. Mmap provides zero pages.
     if(metal)then
        allocate(zp(npartmax))
     end if

  end if

  ! Atomic Dark Matter: dark internal energy per particle
  if(use_adm) then
     allocate(edp(npartmax))
     ! New-run particle energies are initialized after the IC reader.  HDF5
     ! restarts restore edp directly; binary backups do not serialize it.
     ! Dark-H2 nucleus fraction (Phase 2 non-equilibrium tracking):
     ! seed every slot with the primordial value adm_fH2 (explicit init —
     ! do NOT rely on mmap zero-pages for a non-zero seed).
     allocate(xh2p(npartmax))
     xh2p(1:npartmax) = adm_fH2
  end if

  if(star.or.sink)then
     !Read the yield table
     open(33,file=trim(yieldtablefilename),status='old', form='formatted')
     read(33,'(a8,I10)')a1,nmetal
     read(33,'(a8,I10)')a1,nsteps
     read(33,'(a11,I10)')a1,nelt
     yieldtab%na=nsteps
     yieldtab%nz=nmetal
     allocate(elem_list(nelt))
     write(nelt_str,'(I2.2)') nelt
     if(nelt.gt.0)then
        format_string = '(a15,'//trim(nelt_str)//'a3)'
     else
        format_string = '(a15)'
     endif
     read(33,format_string)a1,elem_list

     allocate(tpp(npartmax))
     tpp=0.0
     allocate(mp0(npartmax))
     mp0=0.d0
     allocate(indtab(npartmax))
     indtab=0.d0
!     allocate(cep(npartmax,nelt))
!     cep=0.d0
     call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
     astarconv = 1d9*365.*24.*3600.*scale_t
     allocate(yieldtab%astar(nsteps),yieldtab%zstar(nmetal))
     allocate(yieldtab%Eeject(nsteps,nmetal,nelt))
     allocate(yieldtab%Zeject(nsteps,nmetal),yieldtab%Meject(nsteps,nmetal))
     allocate(yieldtab%NSN1(nsteps,nmetal),yieldtab%NSN2(nsteps,nmetal))
     allocate(yield_table_readline(nelt+5))
     write(nelt_str,'(I2.2)') nelt+5
     format_string = '('//trim(nelt_str)//'e19.11)'
     do i=1,nmetal
        read(33,'(a1,e16.5)')a1,xc1
        yieldtab%zstar(i)=xc1
        do j=1,nsteps
           !time, NSNII, NSNIa, Mej, MZ, and 8 elements (the names and order are stored in elem_list)
           read(33,format_string) yield_table_readline
           yieldtab%astar(j)=yield_table_readline(1)
           yieldtab%NSN2(j,i)=yield_table_readline(2)
           yieldtab%NSN1(j,i)=yield_table_readline(3)
           yieldtab%Meject(j,i)=yield_table_readline(4)
           yieldtab%Zeject(j,i)=yield_table_readline(5)
           do ielt=1,nelt
              yieldtab%Eeject(j,i,ielt)=yield_table_readline(5+ielt)
           enddo
        enddo
     enddo
     close(33)

     ilun=2*ncpu+myid+10

     if(nrestart>0) then
        call title(nrestart,nchar) !I think if this is nrestart = 0 or 1 we need to reset the output1 ones 
     else
        call title(nrestart+1,nchar) !I think if this is nrestart = 0 or 1 we need to reset the output1 ones 
     endif

     if(IOGROUPSIZEREP>0)then
        call title(((myid-1)/IOGROUPSIZEREP)+1,ncharcpu)
        fileloc = 'output_'//TRIM(nchar)//'/group_'//TRIM(ncharcpu)//'/stars_'//TRIM(nchar)//'.out'
     else
        fileloc = 'output_'//TRIM(nchar)//'/stars_'//TRIM(nchar)//'.out'
     endif

     call title(myid,nchar)
     fileloc = TRIM(fileloc)//TRIM(nchar)
     inquire(file=fileloc,exist=file_exist)
     if(file_exist) then
     !resetting the star files on a restart
        open(unit=ilun, file=fileloc, form='formatted')
        close(ilun,STATUS='DELETE')
     endif

  end if

  !--------------------
  ! Read part.tmp file
  !--------------------
  if(nrestart>0)then
     if(use_adm .and. informat /= 'hdf5') then
        if(myid==1) write(*,*) 'ERROR: ADM restarts require informat=''hdf5'' (binary particle backups omit edp)'
        call clean_stop
     end if
#ifdef HDF5
     if(informat == 'hdf5') then
        if(sink) call init_sink_alloc
        call restore_part_hdf5()
        if(myid==1) write(*,*) 'HDF5 PART backup files read completed'
        goto 999
     end if
#endif

     if(varcpu_restart) then
        call restore_part_binary_varcpu()
        if(ncpu_file /= ncpu) then
           call redistribute_particles_by_position()
        else
           if(myid==1) write(*,*) 'Same ncpu restart: skipping particle redistribution'
        end if
        if(myid==1) write(*,*) 'Binary varcpu PART backup files read completed'
        goto 999
     end if

     ilun=2*ncpu+myid+10
     call title(nrestart,nchar)

     if(IOGROUPSIZEREP>0)then
        call title(((myid-1)/IOGROUPSIZEREP)+1,ncharcpu)
        fileloc='output_'//TRIM(nchar)//'/group_'//TRIM(ncharcpu)//'/part_'//TRIM(nchar)//'.out'
     else
        fileloc='output_'//TRIM(nchar)//'/part_'//TRIM(nchar)//'.out'
     endif

     call title(myid,nchar)
     fileloc=TRIM(fileloc)//TRIM(nchar)
     ! Wait for the token
#ifndef WITHOUTMPI
     if(IOGROUPSIZE>0) then
        if (mod(myid-1,IOGROUPSIZE)/=0) then
           call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tagg,&
                & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
        end if
     endif
#endif

     open(unit=ilun,file=fileloc,form='unformatted')
     rewind(ilun)
     read(ilun)ncpu2
     read(ilun)ndim2
     read(ilun)npart2
     read(ilun)localseed
     read(ilun)nstar_tot
     read(ilun)mstar_tot
     read(ilun)mstar_lost
     read(ilun)nsink
     if(ncpu2.ne.ncpu.or.ndim2.ne.ndim)then
        write(*,*)'File part.tmp not compatible'
        write(*,*)'Found   =',ncpu2,ndim2,npart2
        write(*,*)'Expected=',ncpu,ndim,npartmax
        call clean_stop
     end if
     if(npart2.gt.npartmax)then
        if(cosmo.and.pic.and.npartmax_auto)then
           call grow_particle_bundle(npart2)
        else
           write(*,*)'File part.tmp not compatible'
           write(*,*)'Found   =',ncpu2,ndim2,npart2
           write(*,*)'Expected=',ncpu,ndim,npartmax
           call clean_stop
        endif
     endif
     call detect_binary_part_ptype_record(fileloc,npart2,ndim2, &
          has_ptype_record,ptype_layout_status)
     if(ptype_layout_status/=0)then
        write(*,*)'ERROR: cannot determine binary particle-type record layout: ',TRIM(fileloc)
        call clean_stop
     endif
     if((sidm.or.use_adm).and..not.has_ptype_record)then
        write(*,*)'ERROR: binary restart lacks ptypep required to restore SIDM/ADM states: ',TRIM(fileloc)
        call clean_stop
     endif
     if(myid==1)write(*,*)'Binary restart particle-type record present=',has_ptype_record
     ! Read position
     allocate(xdp(1:npart2))
     do idim=1,ndim
        read(ilun)xdp
        xp(1:npart2,idim)=xdp
     end do
     ! Read velocity
     do idim=1,ndim
        read(ilun)xdp
        vp(1:npart2,idim)=xdp
     end do
     ! Read mass
     read(ilun)xdp
     mp(1:npart2)=xdp
     deallocate(xdp)
     ! Read identity
     allocate(isp8(1:npart2))
     read(ilun)isp8
     idp(1:npart2)=isp8
     deallocate(isp8)
     ! Read level
     allocate(isp(1:npart2))
     read(ilun)isp
     levelp(1:npart2)=isp
     deallocate(isp)
     ! The self-describing LagRamses format stores ptypep after levelp.  Older
     ! standard RAMSES binary outputs omit it; detect the layout before reading
     ! so the optional potential and stellar records remain aligned.
     if(has_ptype_record)then
        allocate(isp1(1:npart2))
        read(ilun)isp1
        ptypep(1:npart2)=isp1
        deallocate(isp1)
     endif
#ifdef OUTPUT_PARTICLE_POTENTIAL
     allocate(xdp(1:npart2))
     read(ilun)xdp
     ptcl_phi(1:npart2)=xdp
     deallocate(xdp)
#endif
     
     
     if(star.or.sink)then
        ! Read birth epoch
        allocate(xdp(1:npart2))
        read(ilun)xdp
        tp(1:npart2)=xdp
        if(convert_birth_times) then
           do i = 1, npart2 ! Convert birth time to proper for RT postpr.
              call getProperTime(tp(i),tp(i))
           enddo
        endif
        if(metal)then
           ! Read metallicity
           read(ilun)xdp
           zp(1:npart2)=xdp
        end if

        read(ilun)xdp
        tpp(1:npart2)=xdp
        read(ilun)xdp
        mp0(1:npart2)=xdp
        read(ilun)xdp
        indtab(1:npart2)=xdp
        deallocate(xdp)
     end if

     if(.not.has_ptype_record)then
        ! Legacy files without a ptypep record can recover only the standard
        ! DM/star/sink classes from identity and birth time.
        ptypep(1:npart2)=PTYPE_DM
        do i=1,npart2
           if(idp(i)<0_i8b)then
              ptypep(i)=PTYPE_SINK
           else if(star.or.sink)then
              ! Fortran .and. need not short-circuit; guard tp separately.
              if(idp(i)>0_i8b.and.tp(i)/=0.0d0)then
                 ptypep(i)=PTYPE_STAR
              endif
           endif
        enddo
     endif
     close(ilun)

     !determine NDM
     nDMloc=0
     if(star .or. sink) then
        do i = 1, npart2
           if(idp(i)>0.and.ptypep(i)/=PTYPE_STAR.and.ptypep(i)/=PTYPE_SINK) then
              nDMloc=nDMloc+1
           endif
        enddo
      else
        nDMloc=npart2
      endif
#ifndef LONGINT
     call MPI_ALLREDUCE(nDMloc,nDM,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#else
     tmp_long=nDMloc
     call MPI_ALLREDUCE(tmp_long,nDM,1,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,info)
#endif


     ! Send the token      
#ifndef WITHOUTMPI
     if(IOGROUPSIZE>0) then
        if(mod(myid,IOGROUPSIZE)/=0 .and.(myid.lt.ncpu))then
           dummy_io=1
           call MPI_SEND(dummy_io,1,MPI_INTEGER,myid-1+1,tagg, &
                & MPI_COMM_WORLD,info2)
        end if
     endif
#endif


     if(debug)write(*,*)'part.tmp read for processor ',myid
     npart=npart2

  else     

     filetype_loc=filetype
     if(.not. cosmo)filetype_loc='ascii'

     select case (filetype_loc)

     case ('grafic')

     if(qh_empty_pic.or.qh_stellar_pic)then
        ! Preserve the allocated particle storage and subsequent tree setup.
        npart=0
        nDM=0
        write(*,*) 'RAR_EMPTY_PIC_GRAFIC_V1'
     else if(use_fdm)then
        ! FDM: dark matter is the wavefunction psi (initialized by fdm_init_psi),
        ! so no CDM N-body particles are created from the grafic2 ICs.
        npart=0
        nDM=0
     else

        !----------------------------------------------------
        ! Reading initial conditions GRAFIC2 multigrid arrays
        !----------------------------------------------------
        ipart=0
        ! Loop over initial condition levels
        do ilevel=levelmin,nlevelmax
           
           if(initfile(ilevel)==' ')cycle
           
           ! Mesh size at level ilevel in coarse cell units
           dx=0.5D0**ilevel
           
           ! Set position of cell centers relative to grid center
           do ind=1,twotondim
              iz=(ind-1)/4
              iy=(ind-1-4*iz)/2
              ix=(ind-1-2*iy-4*iz)
              if(ndim>0)xc(ind,1)=(dble(ix)-0.5D0)*dx
              if(ndim>1)xc(ind,2)=(dble(iy)-0.5D0)*dx
              if(ndim>2)xc(ind,3)=(dble(iz)-0.5D0)*dx
           end do
           
           !--------------------------------------------------------------
           ! First step: compute level boundaries and particle positions
           !--------------------------------------------------------------
           i1_min=n1(ilevel)+1; i1_max=0
           i2_min=n2(ilevel)+1; i2_max=0
           i3_min=n3(ilevel)+1; i3_max=0
           ipart_old=ipart
           particle_outside_file=.false.
           
           ! Loop over grids by vector sweeps
           ncache=active(ilevel)%ngrid
           do igrid=1,ncache,nvector
              ngrid=MIN(nvector,ncache-igrid+1)
              do i=1,ngrid
                 ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
              end do
              
              ! Loop over cells
              do ind=1,twotondim
                 do i=1,ngrid
                    ind_cell(i)=ICELL_OF(ind_grid(i),ind)
                 end do
                 do i=1,ngrid
                    xx1=xg(ind_grid(i),1)+xc(ind,1)
                    xx1=(xx1*(dxini(ilevel)/dx)-xoff1(ilevel))/dxini(ilevel)
                    xx2=xg(ind_grid(i),2)+xc(ind,2)
                    xx2=(xx2*(dxini(ilevel)/dx)-xoff2(ilevel))/dxini(ilevel)
                    xx3=xg(ind_grid(i),3)+xc(ind,3)
                    xx3=(xx3*(dxini(ilevel)/dx)-xoff3(ilevel))/dxini(ilevel)
                    ! Convert half-open file coordinates before computing the occupied bounds.
                    i1=floor(xx1)+1
                    i2=floor(xx2)+1
                    i3=floor(xx3)+1
                    i1_min=MIN(i1_min,i1)
                    i1_max=MAX(i1_max,i1)
                    i2_min=MIN(i2_min,i2)
                    i2_max=MAX(i2_max,i2)
                    i3_min=MIN(i3_min,i3)
                    i3_max=MAX(i3_max,i3)
                    keep_part=son(ind_cell(i))==0
                    if(keep_part)then
                       if(i1<1.or.i1>n1(ilevel).or.i2<1.or.i2>n2(ilevel).or.i3<1.or.i3>n3(ilevel)) &
                            particle_outside_file=.true.
                       ipart=ipart+1
                       if(ipart>npartmax)then
                          if(cosmo.and.pic.and.npartmax_auto)then
                             call grow_particle_bundle(ipart)
                          else
                             write(*,*)'Maximum number of particles incorrect'
                             write(*,*)'npartmax should be greater than',ipart
                             call clean_stop
                          endif
                       endif
                       if(ndim>0)xp(ipart,1)=xg(ind_grid(i),1)+xc(ind,1)
                       if(ndim>1)xp(ipart,2)=xg(ind_grid(i),2)+xc(ind,2)
                       if(ndim>2)xp(ipart,3)=xg(ind_grid(i),3)+xc(ind,3)
                       ! A one-fluid DMO GRAFIC load represents total matter,
                       ! even though the extended IC header preserves the
                       ! physical omega_b for provenance and transfer checks.
                       if(hydro)then
                          mp(ipart)=0.5d0**(3*ilevel)*(1.0d0-omega_b/omega_m)
                       else
                          mp(ipart)=0.5d0**(3*ilevel)
                       endif
                    end if
                 end do
              end do
              ! End loop over cells
           end do
           ! End loop over grids
           
           ! Check that all grids are within initial condition region
           error=.false.
           if(active(ilevel)%ngrid>0)then
              if(i1_min<1.or.i1_max>n1(ilevel))error=.true.
              if(i2_min<1.or.i2_max>n2(ilevel))error=.true.
              if(i3_min<1.or.i3_max>n3(ilevel))error=.true.
           end if
           if(error) then
              write(*,*)'Some grid are outside initial conditions sub-volume'
              write(*,*)'for ilevel=',ilevel
              write(*,*)i1_min,i1_max
              write(*,*)i2_min,i2_max
              write(*,*)i3_min,i3_max
              write(*,*)n1(ilevel),n2(ilevel),n3(ilevel)
!jhshin1
!              call clean_stop
!jhshin2
           end if
           if(debug)then
              write(*,*)myid,i1_min,i1_max,i2_min,i2_max,i3_min,i3_max
           endif
           
           !---------------------------------------------------------------------
           ! Second step: read initial condition file and set particle velocities
           !
           ! INCREMENTAL i3-SLAB READ (OOM fix for multi-zoom union grafic ICs).
           ! The Hilbert sub-domain of a rank that owns scattered void cells spans
           ! the WHOLE union bounding box (i1_min..i1_max, i2_min..i2_max,
           ! i3_min..i3_max). Allocating the full bbox for init_array(r4) +
           ! init_array_x(r4) + init_array_id(i8) costs 16 B/cell, i.e. ~1.16 GB
           ! for a 364^3 union per rank -- yet >99% of those cells are masked
           ! background the rank never uses. Across 32 ranks this OOMs (SIGKILL-9).
           !
           ! Fix: walk i3 in slabs of NSLAB3 planes. Per slab allocate only
           ! (i1_min:i1_max, i2_min:i2_max, k0:k1), read those planes, then assign
           ! velocities/positions/ids to exactly the particles whose i3 cell falls
           ! in [k0,k1] (the step-1 particle order is re-walked deterministically,
           ! so ipart<->particle stays identical). Peak memory scales with one
           ! slab, not the whole union. Output is bit-identical to the old code.
           !
           ! Only the single-file stream path (multiple=.false.) -- the one with
           ! the union bbox pathology -- is slabbed. The per-cpu (multiple=.true.)
           ! path reads small per-rank files and keeps the original full-bbox read.
           !---------------------------------------------------------------------
           ! Determine whether IDs / positions are available (set read_ids/read_pos)
           read_ids=.false.
           read_pos=.false.
           if(multiple)then
              call title(myid,nchar)
              filename_id=TRIM(initfile(ilevel))//'/dir_particle_ids/ic_particle_ids.'//TRIM(nchar)
              INQUIRE(file=filename_id,exist=ok)
              if(ok)read_ids=.true.
           else
              filename_id=TRIM(initfile(ilevel))//'/ic_particle_ids'
              INQUIRE(file=filename_id,exist=ok)
              if(ok)read_ids=.true.
              INQUIRE(file=TRIM(initfile(ilevel))//'/ic_poscx',exist=ok)
              if(ok)read_pos=.true.
           endif

           if(read_ids.and.particle_outside_file)then
              write(*,*)'Missing GRAFIC particle ID outside file coverage on rank/level ',myid,ilevel
#ifndef WITHOUTMPI
              call MPI_ABORT(MPI_COMM_WORLD,1,info)
#else
              call clean_stop
#endif
           endif
           ii1lo=max(1,i1_min); ii1hi=min(n1(ilevel),i1_max)
           ii2lo=max(1,i2_min); ii2hi=min(n2(ilevel),i2_max)

           if(multiple)then
              !================================================================
              ! ORIGINAL FULL-BBOX READ (per-cpu files): unchanged. EVERY rank
              ! (incl. empty ones) enters so the IOGROUPSIZE MPI token chain stays
              ! intact; only the init_array copy is guarded by ngrid>0.
              !
              ! NOTE: this branch hard-codes the per-cpu filenames (dir_velcx/
              ! ic_velcx.<nchar>, ...), so it must NEVER be taken for a single-file
              ! (multiple=.false.) IC. The earlier condition `.or. ngrid<=0` wrongly
              ! routed EMPTY ranks of a single-file run here, making them open a
              ! non-existent per-cpu file (severe 29). Single-file empty ranks now
              ! fall through to the slab branch, where i3_min=n3+1>i3_max=0 makes the
              ! slab loop a no-op -- exactly the original single-file behaviour (all
              ! reads there were guarded by ngrid>0, with no MPI token to honour).
              !================================================================
              if(active(ilevel)%ngrid>0)then
                 allocate(init_array(i1_min:i1_max,i2_min:i2_max,i3_min:i3_max))
                 allocate(init_array_x(i1_min:i1_max,i2_min:i2_max,i3_min:i3_max))
                 allocate(init_array_id(i1_min:i1_max,i2_min:i2_max,i3_min:i3_max))
                 init_array=0d0
                 init_array_x=0d0
                 init_array_id=0_i8b
              end if
              allocate(init_plane(1:n1(ilevel),1:n2(ilevel)))
              allocate(init_plane_x(1:n1(ilevel),1:n2(ilevel)))
              allocate(init_plane_id(1:n1(ilevel),1:n2(ilevel)))

              if(read_ids)then
                 if(myid==1)write(*,*)'Reading file '//TRIM(filename_id)
                 ilun=myid+10
#ifndef WITHOUTMPI
                 if(IOGROUPSIZE>0) then
                    if (mod(myid-1,IOGROUPSIZE)/=0) then
                       call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tagg2,&
                            & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
                    end if
                 endif
#endif
                 open(ilun,file=filename_id,form='unformatted')
                 rewind ilun
                 read(ilun) ! skip header record
                 do i3=1,n3(ilevel)
                    read(ilun)((init_plane_id(i1,i2),i1=1,n1(ilevel)),i2=1,n2(ilevel))
                    if(active(ilevel)%ngrid>0)then
                       if(i3.ge.i3_min.and.i3.le.i3_max.and.ii1lo<=ii1hi.and.ii2lo<=ii2hi)then
                          init_array_id(ii1lo:ii1hi,ii2lo:ii2hi,i3)=init_plane_id(ii1lo:ii1hi,ii2lo:ii2hi)
                       end if
                    endif
                 end do
                 close(ilun)
#ifndef WITHOUTMPI
                 if(IOGROUPSIZE>0) then
                    if(mod(myid,IOGROUPSIZE)/=0 .and.(myid.lt.ncpu))then
                       dummy_io=1
                       call MPI_SEND(dummy_io,1,MPI_INTEGER,myid-1+1,tagg2, &
                            & MPI_COMM_WORLD,info2)
                    end if
                 endif
#endif
              endif

              do idim=1,ndim
                 call title(myid,nchar)
                 if(idim==1)filename=TRIM(initfile(ilevel))//'/dir_velcx/ic_velcx.'//TRIM(nchar)
                 if(idim==2)filename=TRIM(initfile(ilevel))//'/dir_velcy/ic_velcy.'//TRIM(nchar)
                 if(idim==3)filename=TRIM(initfile(ilevel))//'/dir_velcz/ic_velcz.'//TRIM(nchar)
                 if(myid==1)write(*,*)'Reading file '//TRIM(filename)
                 ilun=myid+10
#ifndef WITHOUTMPI
                 if(IOGROUPSIZE>0) then
                    if (mod(myid-1,IOGROUPSIZE)/=0) then
                       call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tagg2,&
                            & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
                    end if
                 endif
#endif
                 open(ilun,file=filename,form='unformatted')
                 rewind ilun
                 read(ilun) ! skip first line
                 do i3=1,n3(ilevel)
                    read(ilun)((init_plane(i1,i2),i1=1,n1(ilevel)),i2=1,n2(ilevel))
                    if(active(ilevel)%ngrid>0)then
                       if(i3.ge.i3_min.and.i3.le.i3_max.and.ii1lo<=ii1hi.and.ii2lo<=ii2hi)then
                          init_array(ii1lo:ii1hi,ii2lo:ii2hi,i3)=init_plane(ii1lo:ii1hi,ii2lo:ii2hi)
                       end if
                    endif
                 end do
                 close(ilun)
#ifndef WITHOUTMPI
                 if(IOGROUPSIZE>0) then
                    if(mod(myid,IOGROUPSIZE)/=0 .and.(myid.lt.ncpu))then
                       dummy_io=1
                       call MPI_SEND(dummy_io,1,MPI_INTEGER,myid-1+1,tagg2, &
                            & MPI_COMM_WORLD,info2)
                    end if
                 endif
#endif

                 if(active(ilevel)%ngrid>0)then
                    init_array=dfact(ilevel)*dx/dxini(ilevel)*init_array/vfact(ilevel)
                    ipart=ipart_old
                    ncache=active(ilevel)%ngrid
                    do igrid=1,ncache,nvector
                       ngrid=MIN(nvector,ncache-igrid+1)
                       do i=1,ngrid
                          ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
                       end do
                       do ind=1,twotondim
                          do i=1,ngrid
                             ind_cell(i)=ICELL_OF(ind_grid(i),ind)
                          end do
                          do i=1,ngrid
                             xx1=xg(ind_grid(i),1)+xc(ind,1)
                             xx1=(xx1*(dxini(ilevel)/dx)-xoff1(ilevel))/dxini(ilevel)
                             xx2=xg(ind_grid(i),2)+xc(ind,2)
                             xx2=(xx2*(dxini(ilevel)/dx)-xoff2(ilevel))/dxini(ilevel)
                             xx3=xg(ind_grid(i),3)+xc(ind,3)
                             xx3=(xx3*(dxini(ilevel)/dx)-xoff3(ilevel))/dxini(ilevel)
                             i1=floor(xx1)+1
                             i2=floor(xx2)+1
                             i3=floor(xx3)+1
                             keep_part=son(ind_cell(i))==0
                             if(keep_part)then
                                ipart=ipart+1
                                vp(ipart,idim)=init_array(i1,i2,i3)
                                if(idim==1 .and. read_ids)idp(ipart)=init_array_id(i1,i2,i3)
                                dispmax=max(dispmax,abs(init_array(i1,i2,i3)/dx))
                             end if
                          end do
                       end do
                    end do
                 endif
              end do

              if(active(ilevel)%ngrid>0)deallocate(init_array,init_array_x,init_array_id)
              deallocate(init_plane,init_plane_x,init_plane_id)

           else
              !================================================================
              ! INCREMENTAL i3-SLAB READ (single-file stream, union pathology).
              !================================================================
              block
                integer::nslab3,k0,k1,kk,nk
                real(kind=4),allocatable,dimension(:,:,:)::vx_s,vy_s,vz_s
                real(kind=4),allocatable,dimension(:,:,:)::px_s,py_s,pz_s
                integer(i8b),allocatable,dimension(:,:,:)::id_s

                ! Limit concurrent access to the shared GRAFIC files.  For a
                ! requested R readers, ceil(ncpu/R) consecutive ranks share a
                ! token.  The simultaneously active ranks are therefore
                ! separated by grafic_io_group_size in rank-id space.
                if(grafic_nreaders>0)then
                   grafic_io_group_size=(ncpu+min(grafic_nreaders,ncpu)-1) &
                        & /min(grafic_nreaders,ncpu)
                else
                   grafic_io_group_size=IOGROUPSIZE
                endif
                if(myid==1)then
                   if(grafic_io_group_size>0)then
                      write(*,'(A,I0,A,I0)')'GRAFIC slab I/O: concurrent readers=', &
                           & (ncpu+grafic_io_group_size-1)/grafic_io_group_size, &
                           & ', rank stride=',grafic_io_group_size
                   else
                      write(*,'(A,I0)')'GRAFIC slab I/O: concurrent readers=',ncpu
                   endif
                endif

#ifndef WITHOUTMPI
                if(grafic_io_group_size>0)then
                   if(mod(myid-1,grafic_io_group_size)/=0)then
                      call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tagg3, &
                           & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
                   endif
                endif
#endif

                if(read_ids.and.myid==1)write(*,*)'Reading file '//TRIM(filename_id)
                if(read_pos.and.myid==1)then
                   write(*,*)'Reading file '//TRIM(initfile(ilevel))//'/ic_poscx'
                   write(*,*)'Reading file '//TRIM(initfile(ilevel))//'/ic_poscy'
                   write(*,*)'Reading file '//TRIM(initfile(ilevel))//'/ic_poscz'
                endif
                if(myid==1)then
                   write(*,*)'Reading file '//TRIM(initfile(ilevel))//'/ic_velcx'
                   write(*,*)'Reading file '//TRIM(initfile(ilevel))//'/ic_velcy'
                   write(*,*)'Reading file '//TRIM(initfile(ilevel))//'/ic_velcz'
                endif

                ! Empty ranks still participate in the token chain, but have
                ! no local IC window to allocate or read.
                if(active(ilevel)%ngrid>0)then

                ! Slab thickness: target ~64 MB working set for the velocity slab
                ! (3 r4 + opt 3 r4 + opt i8 over the i1*i2 window). Always >=1.
                nslab3=max(1, 64*1024*1024 / max(1, (i1_max-i1_min+1)*(i2_max-i2_min+1)*16))
                nslab3=min(nslab3, i3_max-i3_min+1)

                ! init_plane buffers (full n1*n2 plane, as the GRAFIC read needs)
                allocate(init_plane(1:n1(ilevel),1:n2(ilevel)))

                do k0=i3_min,i3_max,nslab3
                   k1=min(k0+nslab3-1,i3_max)
                   nk=k1-k0+1
                   allocate(vx_s(i1_min:i1_max,i2_min:i2_max,k0:k1))
                   allocate(vy_s(i1_min:i1_max,i2_min:i2_max,k0:k1))
                   allocate(vz_s(i1_min:i1_max,i2_min:i2_max,k0:k1))
                   vx_s=0.0; vy_s=0.0; vz_s=0.0
                   if(read_pos)then
                      allocate(px_s(i1_min:i1_max,i2_min:i2_max,k0:k1))
                      allocate(py_s(i1_min:i1_max,i2_min:i2_max,k0:k1))
                      allocate(pz_s(i1_min:i1_max,i2_min:i2_max,k0:k1))
                      px_s=0.0; py_s=0.0; pz_s=0.0
                   endif
                   if(read_ids)then
                      allocate(id_s(i1_min:i1_max,i2_min:i2_max,k0:k1))
                      id_s=0_i8b
                   endif

                   ! --- read this slab's planes for all needed fields ---
                   call read_grafic_slab_r4(TRIM(initfile(ilevel))//'/ic_velcx', &
                        & n1(ilevel),n2(ilevel),n3(ilevel),i1_min,i1_max,i2_min,i2_max,k0,k1, &
                        & ii1lo,ii1hi,ii2lo,ii2hi,init_plane,vx_s)
                   call read_grafic_slab_r4(TRIM(initfile(ilevel))//'/ic_velcy', &
                        & n1(ilevel),n2(ilevel),n3(ilevel),i1_min,i1_max,i2_min,i2_max,k0,k1, &
                        & ii1lo,ii1hi,ii2lo,ii2hi,init_plane,vy_s)
                   call read_grafic_slab_r4(TRIM(initfile(ilevel))//'/ic_velcz', &
                        & n1(ilevel),n2(ilevel),n3(ilevel),i1_min,i1_max,i2_min,i2_max,k0,k1, &
                        & ii1lo,ii1hi,ii2lo,ii2hi,init_plane,vz_s)
                   if(read_pos)then
                      call read_grafic_slab_r4(TRIM(initfile(ilevel))//'/ic_poscx', &
                           & n1(ilevel),n2(ilevel),n3(ilevel),i1_min,i1_max,i2_min,i2_max,k0,k1, &
                           & ii1lo,ii1hi,ii2lo,ii2hi,init_plane,px_s)
                      call read_grafic_slab_r4(TRIM(initfile(ilevel))//'/ic_poscy', &
                           & n1(ilevel),n2(ilevel),n3(ilevel),i1_min,i1_max,i2_min,i2_max,k0,k1, &
                           & ii1lo,ii1hi,ii2lo,ii2hi,init_plane,py_s)
                      call read_grafic_slab_r4(TRIM(initfile(ilevel))//'/ic_poscz', &
                           & n1(ilevel),n2(ilevel),n3(ilevel),i1_min,i1_max,i2_min,i2_max,k0,k1, &
                           & ii1lo,ii1hi,ii2lo,ii2hi,init_plane,pz_s)
                   endif
                   if(read_ids)then
                      call read_grafic_slab_i8(TRIM(filename_id), &
                           & n1(ilevel),n2(ilevel),n3(ilevel),i1_min,i1_max,i2_min,i2_max,k0,k1, &
                           & ii1lo,ii1hi,ii2lo,ii2hi,id_s)
                   endif

                   ! Rescale velocity slab to code units; position slab to box units.
                   ! Use the EXACT same dp expression order as the original full-bbox
                   ! code (init_array=dfact*dx/dxini*init_array/vfact) so the stored
                   ! real4 values are bit-identical.
                   do i3=k0,k1
                      do i2=ii2lo,ii2hi
                         do i1=ii1lo,ii1hi
                            vx_s(i1,i2,i3)=real(dfact(ilevel)*dx/dxini(ilevel)*dble(vx_s(i1,i2,i3))/vfact(ilevel),4)
                            vy_s(i1,i2,i3)=real(dfact(ilevel)*dx/dxini(ilevel)*dble(vy_s(i1,i2,i3))/vfact(ilevel),4)
                            vz_s(i1,i2,i3)=real(dfact(ilevel)*dx/dxini(ilevel)*dble(vz_s(i1,i2,i3))/vfact(ilevel),4)
                         end do
                      end do
                   end do
                   if(read_pos)then
                      do i3=k0,k1
                         do i2=ii2lo,ii2hi
                            do i1=ii1lo,ii1hi
                               px_s(i1,i2,i3)=real(dble(px_s(i1,i2,i3))/boxlen_ini,4)
                               py_s(i1,i2,i3)=real(dble(py_s(i1,i2,i3))/boxlen_ini,4)
                               pz_s(i1,i2,i3)=real(dble(pz_s(i1,i2,i3))/boxlen_ini,4)
                            end do
                         end do
                      end do
                   endif

                   ! --- assign to particles whose i3 cell lies in [k0,k1] ---
                   ! Re-walk the deterministic step-1 particle order; advance ipart
                   ! for every keep_part, but write only the in-slab particles.
                   ipart=ipart_old
                   ncache=active(ilevel)%ngrid
                   do igrid=1,ncache,nvector
                      ngrid=MIN(nvector,ncache-igrid+1)
                      do i=1,ngrid
                         ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
                      end do
                      do ind=1,twotondim
                         do i=1,ngrid
                            ind_cell(i)=ICELL_OF(ind_grid(i),ind)
                         end do
                         do i=1,ngrid
                            xx1=xg(ind_grid(i),1)+xc(ind,1)
                            xx1=(xx1*(dxini(ilevel)/dx)-xoff1(ilevel))/dxini(ilevel)
                            xx2=xg(ind_grid(i),2)+xc(ind,2)
                            xx2=(xx2*(dxini(ilevel)/dx)-xoff2(ilevel))/dxini(ilevel)
                            xx3=xg(ind_grid(i),3)+xc(ind,3)
                            xx3=(xx3*(dxini(ilevel)/dx)-xoff3(ilevel))/dxini(ilevel)
                            i1=floor(xx1)+1
                            i2=floor(xx2)+1
                            i3=floor(xx3)+1
                            keep_part=son(ind_cell(i))==0
                            if(keep_part)then
                               ipart=ipart+1
                               if(i3.ge.k0 .and. i3.le.k1)then
                                  vp(ipart,1)=vx_s(i1,i2,i3)
                                  vp(ipart,2)=vy_s(i1,i2,i3)
                                  vp(ipart,3)=vz_s(i1,i2,i3)
                                  if(read_ids)idp(ipart)=id_s(i1,i2,i3)
                                  if(.not.read_pos)then
                                     dispmax=max(dispmax,abs(vx_s(i1,i2,i3)/dx))
                                     dispmax=max(dispmax,abs(vy_s(i1,i2,i3)/dx))
                                     dispmax=max(dispmax,abs(vz_s(i1,i2,i3)/dx))
                                  else
                                     xp(ipart,1)=xg(ind_grid(i),1)+xc(ind,1)+px_s(i1,i2,i3)
                                     xp(ipart,2)=xg(ind_grid(i),2)+xc(ind,2)+py_s(i1,i2,i3)
                                     xp(ipart,3)=xg(ind_grid(i),3)+xc(ind,3)+pz_s(i1,i2,i3)
                                     dispmax=max(dispmax,abs(px_s(i1,i2,i3)/dx))
                                     dispmax=max(dispmax,abs(py_s(i1,i2,i3)/dx))
                                     dispmax=max(dispmax,abs(pz_s(i1,i2,i3)/dx))
                                  endif
                               endif
                            end if
                         end do
                      end do
                   end do

                   deallocate(vx_s,vy_s,vz_s)
                   if(read_pos)deallocate(px_s,py_s,pz_s)
                   if(read_ids)deallocate(id_s)
                end do
                deallocate(init_plane)
                endif

#ifndef WITHOUTMPI
                if(grafic_io_group_size>0)then
                   if(mod(myid,grafic_io_group_size)/=0 .and. myid<ncpu)then
                      dummy_io=1
                      call MPI_SEND(dummy_io,1,MPI_INTEGER,myid-1+1,tagg3, &
                           & MPI_COMM_WORLD,info2)
                   endif
                endif
#endif
              end block
           endif
           
           ! Position files are optional per level. Apply the Zel'dovich
           ! displacement only to particles whose level supplied velocities alone.
           if(.not.read_pos)xp(ipart_old+1:ipart,:)=xp(ipart_old+1:ipart,:)+vp(ipart_old+1:ipart,:)
           if(debug)write(*,*)'npart=',ipart,'/',npartmax,' forPE=',myid,dispmax
      
           
        end do
        ! End loop over levels
        
        ! Initial particle number
        npart=ipart

        !has to be added because we don't track clouds and can't retrieve DM numbers from the total
#ifndef LONGINT
        call MPI_ALLREDUCE(npart,nDM,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#else
        tmp_long=npart
        call MPI_ALLREDUCE(tmp_long,nDM,1,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,info)
#endif


        ! Scale displacement to velocity
        vp(1:npart,1:ndim)=vfact(1)*vp(1:npart,1:ndim)
        
        ! Periodic box
        do ipart=1,npart
#if NDIM>0
           if(xp(ipart,1)<  0.0d0  )xp(ipart,1)=xp(ipart,1)+dble(nx)
           if(xp(ipart,1)>=dble(nx))xp(ipart,1)=xp(ipart,1)-dble(nx)
#endif
#if NDIM>1
           if(xp(ipart,2)<  0.0d0  )xp(ipart,2)=xp(ipart,2)+dble(ny)
           if(xp(ipart,2)>=dble(ny))xp(ipart,2)=xp(ipart,2)-dble(ny)
#endif
#if NDIM>2
           if(xp(ipart,3)<  0.0d0  )xp(ipart,3)=xp(ipart,3)+dble(nz)
           if(xp(ipart,3)>=dble(nz))xp(ipart,3)=xp(ipart,3)-dble(nz)
#endif
        end do
        
#ifndef WITHOUTMPI        

        ! Compute particle Hilbert ordering
        sendbuf=0
        do ipart=1,npart,nvector
           npart2=min(nvector,npart-ipart+1)
           do i=1,npart2
              xx_dp(i,1:3)=xp(ipart+i-1,1:3)
           end do
           call cmp_cpumap(xx_dp,cc,npart2)
           do i=1,npart2
              if(cc(i).ne.myid)sendbuf(cc(i))=sendbuf(cc(i))+1
           end do
        end do
           
        ! Allocate communication buffer in emission
        ! (extra slot twondim+2 carries idp = genetIC Lagrangian ID across the redistribution)
        do icpu=1,ncpu
           ncache=sendbuf(icpu)
           if(ncache>0)then
              allocate(emission(icpu,1)%up(1:ncache,1:twondim+2))
           end if
        end do

        ! Fill communicators
        jpart=0
        sendbuf=0
        do ipart=1,npart,nvector
           npart2=min(nvector,npart-ipart+1)
           do i=1,npart2
              xx_dp(i,1:3)=xp(ipart+i-1,1:3)
           end do
           call cmp_cpumap(xx_dp,cc,npart2)
           do i=1,npart2
              ind=ipart+i-1
              if(cc(i).ne.myid)then
                 icpu=cc(i)
                 sendbuf(icpu)=sendbuf(icpu)+1
                 ibuf=sendbuf(icpu)
                 emission(icpu,1)%up(ibuf,1)=xp(ind,1)
                 emission(icpu,1)%up(ibuf,2)=xp(ind,2)
                 emission(icpu,1)%up(ibuf,3)=xp(ind,3)
                 emission(icpu,1)%up(ibuf,4)=vp(ind,1)
                 emission(icpu,1)%up(ibuf,5)=vp(ind,2)
                 emission(icpu,1)%up(ibuf,6)=vp(ind,3)
                 emission(icpu,1)%up(ibuf,7)=mp(ind)
                 if(read_ids)emission(icpu,1)%up(ibuf,twondim+2)=dble(idp(ind))
              else
                 jpart=jpart+1
                 xp(jpart,1:3)=xp(ind,1:3)
                 vp(jpart,1:3)=vp(ind,1:3)
                 mp(jpart)    =mp(ind)
                 if(read_ids)idp(jpart)=idp(ind)
              endif
           end do
        end do

        ! Communicate virtual particle number to parent cpu
        if(ordering=='ksection') then
           ntotal_ksec = 0
           do icpu = 1, ncpu
              if(sendbuf(icpu) > 0) ntotal_ksec = ntotal_ksec + 1
           end do
           allocate(sbuf_ksec(1:2, 1:max(ntotal_ksec,1)))
           allocate(dcpu_ksec(1:max(ntotal_ksec,1)))
           idx_ksec = 0
           do icpu = 1, ncpu
              if(sendbuf(icpu) > 0) then
                 idx_ksec = idx_ksec + 1
                 dcpu_ksec(idx_ksec) = icpu
                 sbuf_ksec(1, idx_ksec) = dble(myid)
                 sbuf_ksec(2, idx_ksec) = dble(sendbuf(icpu))
              end if
           end do
           call ksection_exchange_dp(sbuf_ksec, ntotal_ksec, dcpu_ksec, 2, rbuf_ksec, nrecv_ksec)
           recvbuf = 0
           do idx_ksec = 1, nrecv_ksec
              recvbuf(nint(rbuf_ksec(1, idx_ksec))) = nint(rbuf_ksec(2, idx_ksec))
           end do
           deallocate(sbuf_ksec, dcpu_ksec, rbuf_ksec)
        else
           call MPI_ALLTOALL(sendbuf,1,MPI_INTEGER,recvbuf,1,MPI_INTEGER,MPI_COMM_WORLD,info)
        end if

        ! Compute total number of newly created particles
        npart_new=0
        do icpu=1,ncpu
           npart_new=npart_new+recvbuf(icpu)
        end do

        if(jpart+npart_new.gt.npartmax)then
           if(cosmo.and.pic.and.npartmax_auto)then
              call grow_particle_bundle(jpart+npart_new)
           else
              write(*,*)'No more free memory for particles'
              write(*,*)'Increase npartmax'
              write(*,*)myid
              write(*,*)jpart,npart_new
              write(*,*)bound_key
              call MPI_ABORT(MPI_COMM_WORLD,1,info)
           endif
        end if

        ! Allocate communication buffer in reception
        do icpu=1,ncpu
           ncache=recvbuf(icpu)
           if(ncache>0)then
              allocate(reception(icpu,1)%up(1:ncache,1:twondim+2))
           end if
        end do

        ! Receive particles
        countrecv=0
        do icpu=1,ncpu
           ncache=recvbuf(icpu)
           if(ncache>0)then
              buf_count=ncache*(twondim+2)
              countrecv=countrecv+1
              call MPI_IRECV(reception(icpu,1)%up,buf_count, &
                   & MPI_DOUBLE_PRECISION,icpu-1,&
                   & tagu,MPI_COMM_WORLD,reqrecv(countrecv),info)
           end if
        end do

        ! Send particles
        countsend=0
        do icpu=1,ncpu
           ncache=sendbuf(icpu)
           if(ncache>0)then
              buf_count=ncache*(twondim+2)
              countsend=countsend+1
              call MPI_ISEND(emission(icpu,1)%up,buf_count, &
                   & MPI_DOUBLE_PRECISION,icpu-1,&
                   & tagu,MPI_COMM_WORLD,reqsend(countsend),info)
           end if
        end do

        ! Wait for full completion of receives
        call MPI_WAITALL(countrecv,reqrecv,statuses,info)
        
        ! Wait for full completion of sends
        call MPI_WAITALL(countsend,reqsend,statuses,info)

        ! Create new particles (IC: all DM, so ptypep=PTYPE_DM explicitly)
        do icpu=1,ncpu
           do ibuf=1,recvbuf(icpu)
              jpart=jpart+1
              xp(jpart,1)=reception(icpu,1)%up(ibuf,1)
              xp(jpart,2)=reception(icpu,1)%up(ibuf,2)
              xp(jpart,3)=reception(icpu,1)%up(ibuf,3)
              vp(jpart,1)=reception(icpu,1)%up(ibuf,4)
              vp(jpart,2)=reception(icpu,1)%up(ibuf,5)
              vp(jpart,3)=reception(icpu,1)%up(ibuf,6)
              mp(jpart)  =reception(icpu,1)%up(ibuf,7)
              if(read_ids)idp(jpart)=nint(reception(icpu,1)%up(ibuf,twondim+2),i8b)
              ptypep(jpart)=PTYPE_DM
           end do
        end do
        
        ! Erase old particles
        do ipart=jpart+1,npart
           xp(ipart,1)=0d0
           xp(ipart,2)=0d0
           xp(ipart,3)=0d0
           vp(ipart,1)=0d0
           vp(ipart,2)=0d0
           vp(ipart,3)=0d0
           mp(ipart)  =0d0
        end do
        npart=jpart

        ! Deallocate communicators
        do icpu=1,ncpu
           if(sendbuf(icpu)>0)deallocate(emission(icpu,1)%up)
           if(recvbuf(icpu)>0)deallocate(reception(icpu,1)%up)
        end do

        write(*,*)'npart=',npart,'/',npartmax,' for PE=',myid
#endif
        

        ! Compute particle initial level
        do ipart=1,npart
           levelp(ipart)=levelmin
        end do

        ! Compute particle initial age and metallicity
        if(star.or.sink)then
           do ipart=1,npart
              tp(ipart)=0d0
              if(metal)then
                 zp(ipart)=0d0
              end if
              tpp(ipart)=0d0
              mp0(ipart)=0d0
              indtab(ipart)=0d0
!              cep(ipart,:nelt)=0d0
           end do
        end if

        ! Compute particle initial identity
        npart_cpu=0; npart_all=0
        npart_cpu(myid)=npart
#ifndef WITHOUTMPI
#ifndef LONGINT
        call MPI_ALLREDUCE(npart_cpu,npart_all,ncpu,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#else
        call MPI_ALLREDUCE(npart_cpu,npart_all,ncpu,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,info)
#endif
        npart_cpu(1)=npart_all(1)
#endif
        do icpu=2,ncpu
           npart_cpu(icpu)=npart_cpu(icpu-1)+npart_all(icpu)
        end do
        if(read_ids)then
           ! idp already holds the genetIC Lagrangian ID (read from ic_particle_ids
           ! and carried through the redistribution); do not overwrite it.
           if(myid==1)write(*,*)'init_part: idp set from genetIC ic_particle_ids (Lagrangian IDs)'
        else if(myid==1)then
           do ipart=1,npart
              idp(ipart)=ipart
           end do
        else
           do ipart=1,npart
              idp(ipart)=npart_cpu(myid-1)+ipart
           end do
        end if

     end if  ! GRAFIC particle initialization

     case ('ascii')

        ! Local particle count
        ipart=0

        if(TRIM(initfile(levelmin)).NE.' ')then

        filename=TRIM(initfile(levelmin))//'/ic_part'
        if(myid==1)then
           open(10,file=filename,form='formatted')
           indglob=0
        end if
        eof=.false.

        do while (.not.eof)
           xx=0.0
           if(myid==1)then
              jpart=0
              do i=1,nvector
                 if(bimond_twin_matter)then
                    read(10,'(A)',iostat=bimond_read_status)bimond_ic_line
                    if(bimond_read_status<0)exit
                    if(bimond_read_status==0) &
                         read(bimond_ic_line,*,iostat=bimond_read_status)xx1,xx2,xx3,vv1,vv2,vv3,mm1,bimond_ptype
                    if(bimond_read_status/=0)then
                       write(*,'(A)') 'ERROR: malformed eight-column BIMOND ASCII particle record'
                       call clean_stop
                    endif
                    if(bimond_read_status/=0.or. &
                         (bimond_ptype/=int(PTYPE_STAR).and.bimond_ptype/=int(PTYPE_TWIN)).or.mm1<=0d0)then
                       write(*,'(A)') 'ERROR: twin BIMOND ASCII IC requires positive mass and ptype 1 or 30'
                       call clean_stop
                    endif
                    if(.not.all(ieee_is_finite([xx1,xx2,xx3,vv1,vv2,vv3,mm1])).or. &
                         any([xx1,xx2,xx3]<-boxlen/2d0).or.any([xx1,xx2,xx3]>=boxlen/2d0))then
                       write(*,'(A)') 'ERROR: BIMOND particle state must be finite and inside the periodic box'
                       call clean_stop
                    endif
                    bimond_types(i)=bimond_ptype
                 else
                    read(10,*,end=100)xx1,xx2,xx3,vv1,vv2,vv3,mm1
                 endif
                 jpart=jpart+1
                 indglob=indglob+1
                 xx(i,1)=xx1+boxlen/2.0
                 xx(i,2)=xx2+boxlen/2.0
                 xx(i,3)=xx3+boxlen/2.0
                 vv(i,1)=vv1
                 vv(i,2)=vv2
                 vv(i,3)=vv3
                 mm(i  )=mm1
                 ii(i  )=indglob
              end do
100           continue
              if(jpart<nvector)eof=.true.
           endif
           buf_count=nvector*3
#ifndef WITHOUTMPI
           call MPI_BCAST(xx,buf_count,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,info)
           call MPI_BCAST(vv,buf_count,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,info)
           call MPI_BCAST(mm,nvector  ,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,info)
           call MPI_BCAST(ii,nvector  ,MPI_INTEGER         ,0,MPI_COMM_WORLD,info)
           if(bimond_twin_matter) &
                call MPI_BCAST(bimond_types,nvector,MPI_INTEGER,0,MPI_COMM_WORLD,info)
           call MPI_BCAST(eof,1       ,MPI_LOGICAL         ,0,MPI_COMM_WORLD,info)
           call MPI_BCAST(jpart,1     ,MPI_INTEGER         ,0,MPI_COMM_WORLD,info)
           call cmp_cpumap(xx,cc,jpart)
#endif


           do i=1,jpart
#ifndef WITHOUTMPI
              if(cc(i)==myid)then
#endif
                ipart=ipart+1
                if(ipart>npartmax)then
                    if(cosmo.and.pic.and.npartmax_auto)then
                       call grow_particle_bundle(ipart)
                    else
                       write(*,*)'Maximum number of particles incorrect'
                       write(*,*)'npartmax should be greater than',ipart
                       call clean_stop
                    endif
                endif
                 xp(ipart,1:3)=xx(i,1:3)
                 vp(ipart,1:3)=vv(i,1:3)
                 mp(ipart)    =mm(i)
                 levelp(ipart)=levelmin
                 idp(ipart)   =ii(i)
                 if(bimond_twin_matter)ptypep(ipart)=int(bimond_types(i),kind=1)
#ifndef WITHOUTMPI
              endif
#endif
           enddo

        end do

        if(myid==1)close(10)

        end if
        npart=ipart
        
        !has to be added because we don't track clouds and can't retrieve DM numbers from the total
#ifndef LONGINT
        call MPI_ALLREDUCE(npart,nDM,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#else
        tmp_long=npart
        call MPI_ALLREDUCE(tmp_long,nDM,1,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,info)
#endif

        ! Compute total number of particle
        npart_cpu=0; npart_all=0
        npart_cpu(myid)=npart
#ifndef WITHOUTMPI
#ifndef LONGINT
        call MPI_ALLREDUCE(npart_cpu,npart_all,ncpu,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#else
        call MPI_ALLREDUCE(npart_cpu,npart_all,ncpu,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,info)
#endif
        npart_cpu(1)=npart_all(1)

#endif
        do icpu=2,ncpu
           npart_cpu(icpu)=npart_cpu(icpu-1)+npart_all(icpu)
        end do
        if(debug)write(*,*)'npart=',npart,'/',npart_cpu(ncpu)

     case ('gadget')
        call load_gadget

     case DEFAULT
        write(*,*) 'Unsupported format file ' // filetype
        call clean_stop

     end select
  end if

999 continue  ! HDF5 restore jumps here

  ! Set the specific internal energy of newly created ADM macro-particles.
  ! dark_cooling_fine uses T_D=(2/3) edp rho/(n_D k_B); n_D/rho=1/m_p'.
  ! Do not overwrite HDF5-restored thermodynamic state.
  if(use_adm .and. nrestart==0) then
     call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
     edp_init = 1.5d0*kB_cgs*adm_T_init/(adm_mp*GeV_to_g*scale_v**2)
     do ipart=1,npart
        if(idp(ipart)>0 .and. ptypep(ipart)/=PTYPE_STAR .and. &
             & ptypep(ipart)/=PTYPE_SINK) edp(ipart)=edp_init
     end do
     if(myid==1) write(*,'(A,ES12.4,A,ES12.4)') &
          ' ADM new-run temperature initialized: T_D=',adm_T_init,' K, edp=',edp_init
  end if

  call getmem(real_mem)
  call MPI_ALLREDUCE(real_mem,real_mem_tot,1,MPI_REAL,MPI_MAX,MPI_COMM_WORLD,info)
  if(myid==1) then
      call writemem(real_mem_tot)
  endif

  if(qh_stellar_pic.and.sink)then
     ! The legacy Bondi sampler extends four proper finest-cell widths.
     ! Reject oversized clouds before the first create_sink builds proxies.
     if((create_sinks.neqv.qh_fresh_sink).or.sink_refine.or..not.bondi.or.accretion_scheme/='bondi'.or. &
          .not.ieee_is_finite(aexp).or.aexp<=8d0*0.5d0**nlevelmax)then
        write(*,*) 'Composite sink mode mismatch or invalid Bondi sampling radius'
        call clean_stop
     endif
  endif
  if(sink .and. .not. allocated(idsink)) call init_sink
  if(qh_stellar_pic.and.sink.and..not.qh_checkpoint_restored)then
     initial_part_count=npart
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(npart,initial_part_count,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
     if(info/=MPI_SUCCESS)call qumond_history_abort()
#endif
     if(qh_fresh_sink)then
        if(nsink/=0.or.initial_part_count/=0.or.nDM/=0.or.ichem/=7.or. &
             nvar/=merge(19,18,rar_composite_birth).or.nsinkmax<1.or. &
             .not.ieee_is_finite(Mseed).or.Mseed<=0.d0)then
           write(*,*) 'Fresh composite sink needs empty ICs, matching fields and a positive seed mass'
           call clean_stop
        endif
        write(*,*) 'RAR_QUMOND_FRESH_V1',aexp,Mseed,4d0*0.5d0**nlevelmax/aexp
     else if(nsink<1.or.initial_part_count/=nsink.or.nDM/=0)then
        write(*,*) 'Composite stellar PIC requires one initial particle per physical sink and no other particles'
        call clean_stop
     else
        write(*,*) 'RAR_QUMOND_SEED_V1',aexp,msink(1),4d0*0.5d0**nlevelmax/aexp
     endif
  endif

  ! Admit ordinary stars/sinks and explicitly selected twin particles only.
  ! A generic CDM tag must never silently become baryons or twin matter.
  if(use_bimond)then
     bimond_nonbaryon_loc=0_8
     bimond_twin_loc=0_8
     do ipart=1,npart
        if(mp(ipart)>0d0.and. &
             & ptypep(ipart)/=PTYPE_STAR.and.ptypep(ipart)/=PTYPE_SINK)then
           if(bimond_twin_matter.and.ptypep(ipart)==PTYPE_TWIN)then
              bimond_twin_loc=bimond_twin_loc+1_8
           else
              bimond_nonbaryon_loc=bimond_nonbaryon_loc+1_8
           endif
        endif
     enddo
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(bimond_nonbaryon_loc,bimond_nonbaryon_all,1, &
          & MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,info)
#else
     bimond_nonbaryon_all=bimond_nonbaryon_loc
#endif
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(bimond_twin_loc,bimond_twin_all,1,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,info)
#else
     bimond_twin_all=bimond_twin_loc
#endif
     if(bimond_twin_matter.and.bimond_twin_all==0_8)then
        if(myid==1)write(*,'(A)') 'ERROR: twin BIMOND requested but no positive-mass tagged twin particles loaded'
        call clean_stop
     endif
     if(bimond_nonbaryon_all>0_8)then
        if(myid==1)write(*,'(A,I0)') &
             'ERROR: BIMOND rejects unsupported gravitating particle types; count=', &
             bimond_nonbaryon_all
        if(myid==1)write(*,'(A)') &
             '       CDM is not twin matter. Twin ICs require bimond_twin_matter and explicit ptype=30.'
        call clean_stop
     endif
     if(myid==1)write(*,'(A,I0)') ' BIMOND IC check passed; tagged twin count=',bimond_twin_all
  endif

end subroutine init_part
!################################################################
!################################################################
! Read a contiguous i3-slab [k0:k1] of a single-file GRAFIC2 r4 field
! (stream access) into slab(:,:,k0:k1), copying only the [ii1lo:ii1hi,
! ii2lo:ii2hi] window of each plane. Used by the incremental slab reader
! in init_part to bound peak memory for multi-zoom union ICs.
!################################################################
subroutine read_grafic_slab_r4(fname,nn1,nn2,nn3,i1_min,i1_max,i2_min,i2_max,k0,k1, &
     & ii1lo,ii1hi,ii2lo,ii2hi,plane_buf,slab)
  implicit none
  character(LEN=*),intent(in)::fname
  integer,intent(in)::nn1,nn2,nn3,i1_min,i1_max,i2_min,i2_max,k0,k1
  integer,intent(in)::ii1lo,ii1hi,ii2lo,ii2hi
  real(kind=4),intent(inout)::plane_buf(1:nn1,1:nn2)
  ! explicit-shape slab (no interface needed); matches caller's bounds exactly
  real(kind=4),intent(inout)::slab(i1_min:i1_max,i2_min:i2_max,k0:k1)
  integer::i3,i1,i2,ios
  integer(kind=4)::header_payload,plane_payload
  integer(kind=8)::byte_pos,hdr_bytes,plane_bytes,expected_plane_payload
  ! Only planes that EXIST in the IC sub-grid (i3 in [1,nn3]) are read; out-of-IC
  ! i3 slices are left at the slab's pre-zeroed value, exactly as the original
  ! full-bbox reader does (do i3=max(1,i3_min),min(n3,i3_max)). This avoids the
  ! out-of-file byte_pos (severe 24 EOF) that a multi-zoom union offset level hits
  ! when the rank bounding box runs below 1 or above n3.
  open(10,file=fname,access='stream',form='unformatted',status='old')
  header_payload=0
  read(10,pos=1,iostat=ios)header_payload
  if(ios/=0 .or. (header_payload/=44 .and. header_payload/=48))then
     write(*,*)'Invalid GRAFIC header record in ',TRIM(fname),header_payload,ios
     close(10)
     call clean_stop
  endif
  hdr_bytes=int(header_payload,8)+8_8
  plane_payload=0
  read(10,pos=hdr_bytes+1_8,iostat=ios)plane_payload
  expected_plane_payload=int(nn1,8)*int(nn2,8)*4_8
  if(ios/=0 .or. int(plane_payload,8)/=expected_plane_payload)then
     write(*,*)'Invalid GRAFIC r4 plane record in ',TRIM(fname), &
          & plane_payload,expected_plane_payload,ios
     close(10)
     call clean_stop
  endif
  plane_bytes=int(plane_payload,8)+8_8
  do i3=max(1,k0),min(nn3,k1)
     byte_pos=hdr_bytes+int(i3-1,8)*plane_bytes+5_8
     read(10,pos=byte_pos)((plane_buf(i1,i2),i1=1,nn1),i2=1,nn2)
     do i2=ii2lo,ii2hi
        do i1=ii1lo,ii1hi
           slab(i1,i2,i3)=plane_buf(i1,i2)
        end do
     end do
  end do
  close(10)
end subroutine read_grafic_slab_r4
!################################################################
subroutine read_grafic_slab_i8(fname,nn1,nn2,nn3,i1_min,i1_max,i2_min,i2_max,k0,k1, &
     & ii1lo,ii1hi,ii2lo,ii2hi,slab)
  use amr_parameters, ONLY: i8b
  implicit none
  character(LEN=*),intent(in)::fname
  integer,intent(in)::nn1,nn2,nn3,i1_min,i1_max,i2_min,i2_max,k0,k1
  integer,intent(in)::ii1lo,ii1hi,ii2lo,ii2hi
  integer(i8b),intent(inout)::slab(i1_min:i1_max,i2_min:i2_max,k0:k1)
  integer(i8b),allocatable::plane_buf(:,:)
  integer::i3,i1,i2,ios
  integer(kind=4)::header_payload,plane_payload
  integer(kind=8)::byte_pos,hdr_bytes,plane_bytes,expected_plane_payload
  allocate(plane_buf(1:nn1,1:nn2))
  ! See read_grafic_slab_r4: clamp i3 to the IC sub-grid [1,nn3]; out-of-IC i3
  ! planes are left pre-zeroed, matching the original full-bbox reader.
  open(10,file=fname,access='stream',form='unformatted',status='old')
  header_payload=0
  read(10,pos=1,iostat=ios)header_payload
  if(ios/=0 .or. (header_payload/=44 .and. header_payload/=48))then
     write(*,*)'Invalid GRAFIC header record in ',TRIM(fname),header_payload,ios
     close(10)
     call clean_stop
  endif
  hdr_bytes=int(header_payload,8)+8_8
  plane_payload=0
  read(10,pos=hdr_bytes+1_8,iostat=ios)plane_payload
  expected_plane_payload=int(nn1,8)*int(nn2,8)*8_8
  if(ios/=0 .or. int(plane_payload,8)/=expected_plane_payload)then
     write(*,*)'Invalid GRAFIC i8 plane record in ',TRIM(fname), &
          & plane_payload,expected_plane_payload,ios
     close(10)
     call clean_stop
  endif
  plane_bytes=int(plane_payload,8)+8_8
  do i3=max(1,k0),min(nn3,k1)
     byte_pos=hdr_bytes+int(i3-1,8)*plane_bytes+5_8
     read(10,pos=byte_pos)((plane_buf(i1,i2),i1=1,nn1),i2=1,nn2)
     do i2=ii2lo,ii2hi
        do i1=ii1lo,ii1hi
           slab(i1,i2,i3)=plane_buf(i1,i2)
        end do
     end do
  end do
  close(10)
  deallocate(plane_buf)
end subroutine read_grafic_slab_i8
!################################################################

subroutine restore_part_binary_varcpu
  use amr_commons
  use pm_commons
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer :: icpu_file, idim, i, info, ilun
  integer :: ncpu2, ndim2, npart2, npart_this, ptype_layout_status
  integer :: ipart, nread, read_start, read_end
  integer :: nDMloc
  integer(i8b) :: npart_total, npp, remainder, my_offset, tmp_long
  integer(i8b) :: global_offset, file_start, file_end, my_start, my_end
  integer :: my_npart
  integer, allocatable :: npart_per_file(:)
  real(dp), allocatable :: xdp(:)
  integer(i8b), allocatable :: isp8(:)
  integer, allocatable :: isp(:)
  integer(kind=1), allocatable :: isp1(:)
  logical :: has_ptype_record
  character(LEN=80) :: fileloc
  character(LEN=5) :: nchar, ncharcpu

  if(myid==1) write(*,*) 'Binary varcpu particle restore: ncpu_file=', ncpu_file

  ilun = 99

  ! Step 1: Rank 0 reads headers from all files to get npart counts
  allocate(npart_per_file(ncpu_file))
  if(myid == 1) then
     call title(nrestart, nchar)
     do icpu_file = 1, ncpu_file
        if(IOGROUPSIZEREP>0)then
           call title(((icpu_file-1)/IOGROUPSIZEREP)+1, ncharcpu)
           fileloc='output_'//TRIM(nchar)//'/group_'//TRIM(ncharcpu)//'/part_'//TRIM(nchar)//'.out'
        else
           fileloc='output_'//TRIM(nchar)//'/part_'//TRIM(nchar)//'.out'
        endif
        call title(icpu_file, ncharcpu)
        fileloc=TRIM(fileloc)//TRIM(ncharcpu)

        open(unit=ilun, file=fileloc, form='unformatted')
        read(ilun) ncpu2
        read(ilun) ndim2
        read(ilun) npart2
        npart_per_file(icpu_file) = npart2
        if(icpu_file == 1) then
           ! Read global scalar values from file 1
           read(ilun) localseed
           read(ilun) nstar_tot
           read(ilun) mstar_tot
           read(ilun) mstar_lost
           read(ilun) nsink
        end if
        close(ilun)
     end do
  end if

  ! Broadcast header info
  call MPI_BCAST(npart_per_file, ncpu_file, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
  call MPI_BCAST(localseed, IRandNumSize, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
  ! Fix: varcpu restore reads localseed from file 1 only, giving all CPUs the
  ! same seed.  Reset to -1 so that star_formation reinitialises unique
  ! per-CPU seeds via rans(ncpu, iseed, allseed).
  localseed(1) = -1
#ifndef LONGINT
  call MPI_BCAST(nstar_tot, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
#else
  call MPI_BCAST(nstar_tot, 1, MPI_INTEGER8, 0, MPI_COMM_WORLD, info)
#endif
  call MPI_BCAST(mstar_tot, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
  call MPI_BCAST(mstar_lost, 1, MPI_DOUBLE_PRECISION, 0, MPI_COMM_WORLD, info)
  call MPI_BCAST(nsink, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, info)

  ! Step 2: Compute total particles and even distribution
  npart_total = 0
  do icpu_file = 1, ncpu_file
     npart_total = npart_total + npart_per_file(icpu_file)
  end do

  npp = npart_total / ncpu
  remainder = npart_total - npp * ncpu
  if(myid <= int(remainder)) then
     my_npart = int(npp + 1)
     my_offset = (npp + 1) * int(myid - 1, i8b)
  else
     my_npart = int(npp)
     my_offset = (npp + 1) * remainder + npp * int(myid - 1 - remainder, i8b)
  end if

  if(my_npart > npartmax) then
     if(cosmo.and.pic.and.npartmax_auto)then
        call grow_particle_bundle(my_npart)
     else
        write(*,*) 'ERROR: my_npart > npartmax', my_npart, npartmax, ' myid=', myid
        call clean_stop
     endif
  end if

  if(myid==1) write(*,*) 'Binary varcpu particles: total=', npart_total, &
       ' per rank ~', npp

  ! Step 3: Read from relevant files
  ipart = 0
  global_offset = 0
  my_start = my_offset + 1
  my_end = my_offset + my_npart

  call title(nrestart, nchar)

  do icpu_file = 1, ncpu_file
     npart_this = npart_per_file(icpu_file)
     file_start = global_offset + 1
     file_end = global_offset + npart_this

     if(file_end < my_start .or. file_start > my_end .or. npart_this == 0) then
        global_offset = global_offset + npart_this
        cycle
     end if

     ! Compute overlap: which particles in this file belong to me
     read_start = int(max(file_start, my_start) - global_offset)
     read_end = int(min(file_end, my_end) - global_offset)
     nread = read_end - read_start + 1

     ! Open file
     if(IOGROUPSIZEREP>0)then
        call title(((icpu_file-1)/IOGROUPSIZEREP)+1, ncharcpu)
        fileloc='output_'//TRIM(nchar)//'/group_'//TRIM(ncharcpu)//'/part_'//TRIM(nchar)//'.out'
     else
        fileloc='output_'//TRIM(nchar)//'/part_'//TRIM(nchar)//'.out'
     endif
     call title(icpu_file, ncharcpu)
     fileloc=TRIM(fileloc)//TRIM(ncharcpu)

     call detect_binary_part_ptype_record(fileloc,npart_this,ndim, &
          has_ptype_record,ptype_layout_status)
     if(ptype_layout_status/=0)then
        write(*,*)'ERROR: cannot determine binary particle-type record layout: ',TRIM(fileloc)
        call clean_stop
     endif
     if((sidm.or.use_adm).and..not.has_ptype_record)then
        write(*,*)'ERROR: binary restart lacks ptypep required to restore SIDM/ADM states: ',TRIM(fileloc)
        call clean_stop
     endif

     open(unit=ilun, file=fileloc, form='unformatted')
     ! Skip header (8 records)
     do i = 1, 8
        read(ilun)
     end do

     ! Read positions
     allocate(xdp(1:npart_this))
     do idim = 1, ndim
        read(ilun) xdp
        xp(ipart+1:ipart+nread, idim) = xdp(read_start:read_end)
     end do
     ! Read velocities
     do idim = 1, ndim
        read(ilun) xdp
        vp(ipart+1:ipart+nread, idim) = xdp(read_start:read_end)
     end do
     ! Read mass
     read(ilun) xdp
     mp(ipart+1:ipart+nread) = xdp(read_start:read_end)
     deallocate(xdp)

     ! Read identity (i8b)
     allocate(isp8(1:npart_this))
     read(ilun) isp8
     idp(ipart+1:ipart+nread) = isp8(read_start:read_end)
     deallocate(isp8)

     ! Read level
     allocate(isp(1:npart_this))
     read(ilun) isp
     levelp(ipart+1:ipart+nread) = isp(read_start:read_end)
     deallocate(isp)

     ! The standard RAMSES layout omits ptypep; LagRamses writes it after
     ! levelp.  Keep the following optional records aligned for either format.
     if(has_ptype_record)then
        allocate(isp1(1:npart_this))
        read(ilun) isp1
        ptypep(ipart+1:ipart+nread) = isp1(read_start:read_end)
        deallocate(isp1)
     endif

#ifdef OUTPUT_PARTICLE_POTENTIAL
     allocate(xdp(1:npart_this))
     read(ilun) xdp
     ptcl_phi(ipart+1:ipart+nread) = xdp(read_start:read_end)
     deallocate(xdp)
#endif

     if(star .or. sink) then
        allocate(xdp(1:npart_this))
        ! Read birth epoch
        read(ilun) xdp
        tp(ipart+1:ipart+nread) = xdp(read_start:read_end)
        ! Read metallicity
        if(metal) then
           read(ilun) xdp
           zp(ipart+1:ipart+nread) = xdp(read_start:read_end)
        end if
        ! Read tpp
        read(ilun) xdp
        tpp(ipart+1:ipart+nread) = xdp(read_start:read_end)
        ! Read mp0
        read(ilun) xdp
        mp0(ipart+1:ipart+nread) = xdp(read_start:read_end)
        ! Read indtab
        read(ilun) xdp
        indtab(ipart+1:ipart+nread) = xdp(read_start:read_end)
        deallocate(xdp)
     end if

     if(.not.has_ptype_record)then
        ptypep(ipart+1:ipart+nread)=PTYPE_DM
        do i=ipart+1,ipart+nread
           if(idp(i)<0_i8b)then
              ptypep(i)=PTYPE_SINK
           else if(star.or.sink)then
              if(idp(i)>0_i8b.and.tp(i)/=0.0d0)ptypep(i)=PTYPE_STAR
           endif
        enddo
     endif

     close(ilun)
     ipart = ipart + nread
     global_offset = global_offset + npart_this
  end do

  npart = ipart

  ! Compute nDM
  nDMloc = 0
  if(star .or. sink) then
     do i = 1, npart
        if(idp(i) > 0 .and. ptypep(i) /= PTYPE_STAR .and. ptypep(i) /= PTYPE_SINK) nDMloc = nDMloc + 1
     end do
  else
     nDMloc = npart
  end if
#ifndef LONGINT
  call MPI_ALLREDUCE(nDMloc, nDM, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, info)
#else
  tmp_long = nDMloc
  call MPI_ALLREDUCE(tmp_long, nDM, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, info)
#endif

  deallocate(npart_per_file)

  if(myid==1) write(*,*) 'Binary varcpu particle restore done. npart_total=', npart_total

end subroutine restore_part_binary_varcpu
!################################################################
! Detect whether a binary part file has the compact ptypep record.  Newer
! outputs carry part_file_descriptor.txt; older files are distinguished by
! their exact sequential-unformatted size without attempting a mismatched
! READ (which can leave a Fortran unit's position undefined).
!################################################################
subroutine detect_binary_part_ptype_record(filename,npart_in,ndim_in,has_record,status)
  use amr_commons
  use pm_commons
  implicit none
  character(len=*),intent(in)::filename
  integer,intent(in)::npart_in,ndim_in
  logical,intent(out)::has_record
  integer,intent(out)::status
  character(len=512)::descriptor,line
  integer::idesc,unit,ios,version,header_iolen,header_int_probe
  integer::i1_iolen,int_iolen,i8_iolen,dp_iolen,nreal_records,nrecords
  integer(kind=8)::file_size,base_payload,expected_without,expected_with
  integer(kind=8)::probe_size,marker_overhead
  integer::probe_unit,probe_int
  integer(kind=8)::probe_i8
  integer(kind=1)::probe_i1
  real(dp)::probe_dp
  logical::descriptor_exists,found_version,found_columns,found_ptype

  has_record=.false.
  status=0
  descriptor=' '
  idesc=index(trim(filename),'part_',back=.true.)
  if(idesc>1)then
     descriptor=filename(1:idesc-1)//'part_file_descriptor.txt'
     inquire(file=trim(descriptor),exist=descriptor_exists,iostat=ios)
     if(ios/=0)then
        status=1
        return
     endif
     if(descriptor_exists)then
        open(newunit=unit,file=trim(descriptor),status='old',form='formatted', &
             action='read',iostat=ios)
        if(ios/=0)then
           status=2
           return
        endif
        found_version=.false.
        found_columns=.false.
        found_ptype=.false.
        version=-1
        do
           read(unit,'(A)',iostat=ios)line
           if(ios<0)exit
           if(ios>0)exit
           if(index(line,'# version:')==1)then
              read(line(11:),*,iostat=ios)version
              if(ios/=0)exit
              found_version=.true.
           endif
           if(index(line,'# ivar, variable_name, variable_type')==1)found_columns=.true.
           if(index(line,'ptypep')>0)found_ptype=.true.
        enddo
        close(unit)
        if(ios>0.or..not.found_version.or..not.found_columns.or.version/=1)then
           status=3
           return
        endif
        has_record=found_ptype
        return
     endif
  endif

  ! Header and array payload lengths, all in Fortran file-storage units.
  inquire(iolength=header_iolen)header_int_probe,header_int_probe,header_int_probe,localseed, &
       nstar_tot,mstar_tot,mstar_lost,nsink
  inquire(iolength=i1_iolen)probe_i1
  inquire(iolength=int_iolen)probe_int
  inquire(iolength=i8_iolen)probe_i8
  inquire(iolength=dp_iolen)probe_dp

  ! Measure this compiler's sequential-unformatted record framing on a
  ! scratch file, rather than assuming a particular marker width.
  open(newunit=probe_unit,status='scratch',form='unformatted', &
       access='sequential',action='write',iostat=ios)
  if(ios/=0)then
     status=4
     return
  endif
  write(probe_unit,iostat=ios)probe_int
  if(ios==0)inquire(unit=probe_unit,size=probe_size,iostat=ios)
  close(probe_unit)
  if(ios/=0)then
     status=4
     return
  endif
  marker_overhead=probe_size-int(int_iolen,8)
  if(marker_overhead<=0)then
     status=4
     return
  endif

  inquire(file=trim(filename),size=file_size,iostat=ios)
  if(ios/=0)then
     status=5
     return
  endif

  nreal_records=2*ndim_in+1
#ifdef OUTPUT_PARTICLE_POTENTIAL
  nreal_records=nreal_records+1
#endif
  if(star.or.sink)nreal_records=nreal_records+4+merge(1,0,metal)
  nrecords=8+nreal_records+2
  base_payload=int(header_iolen,8)+int(npart_in,8)*( &
       int(nreal_records,8)*int(dp_iolen,8)+int(i8_iolen,8)+int(int_iolen,8))
  expected_without=base_payload+int(nrecords,8)*marker_overhead
  expected_with=expected_without+int(npart_in,8)*int(i1_iolen,8)+marker_overhead

  if(file_size==expected_with)then
     has_record=.true.
  else if(file_size==expected_without)then
     has_record=.false.
  else
     status=6
  endif
end subroutine detect_binary_part_ptype_record
!################################################################
!################################################################
!################################################################
subroutine redistribute_particles_by_position()
  ! After varcpu particle restore, particles are distributed by global
  ! index (not position), so some particles may be on the wrong CPU.
  ! This routine redistributes them by position using cmp_cpumap,
  ! so that init_tree works correctly.
  ! Uses the shared adaptive sparse-P2P/k-section/Alltoallv router.
  use amr_commons
  use pm_commons
  use dynamic_exchange, only: choose_exchange_backend, exchange_dp_sorted, &
       exchange_i8_sorted, exchange_int_sorted, exchange_i1_sorted
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer :: ipart, icpu, i, info, idim, npart1, npart_new, nsource
  integer :: exchange_backend, record_bytes
  integer, allocatable :: target_cpu(:), sort_index(:), source_index(:)
  integer :: nsend(1:ncpu), nrecv(1:ncpu)
  integer :: sdispls(1:ncpu), rdispls(1:ncpu)
  integer :: offsets(1:ncpu)
  real(dp), allocatable :: sendbuf_dp(:), recvbuf_dp(:)
  integer(i8b), allocatable :: sendbuf_i8(:), recvbuf_i8(:)
  integer, allocatable :: sendbuf_int(:), recvbuf_int(:)
  integer(kind=1), allocatable :: sendbuf_i1(:), recvbuf_i1(:)
  real(dp), dimension(1:nvector, 1:ndim) :: xtmp
  integer, dimension(1:nvector) :: ctmp
  integer :: nlocal
  integer :: itag

  ! This routine is called during initialization, before the particle tree and
  ! its free-list holes exist.  Restart/IC readers populate the dense range
  ! 1:npart; scanning npartmax would inspect untouched capacity and can mistake
  ! dirty allocator pages for particles.
  nsource = npart
  allocate(source_index(max(nsource,1)))
  do ipart=1,nsource; source_index(ipart)=ipart; end do
  if(myid==1) write(*,*) 'Redistributing particles by position...'

  ! Step 1: Compute target CPU for each particle
  allocate(target_cpu(max(nsource,1)))
  do ipart = 1, nsource, nvector
     npart1 = min(nvector, nsource - ipart + 1)
     do i = 1, npart1
        xtmp(i, 1:ndim) = xp(source_index(ipart+i-1), 1:ndim)
     end do
     call cmp_cpumap(xtmp, ctmp, npart1)
     do i = 1, npart1
        target_cpu(ipart + i - 1) = ctmp(i)
     end do
  end do

  ! Step 2: Count particles going to each CPU
  nsend = 0
  do ipart = 1, nsource
     nsend(target_cpu(ipart)) = nsend(target_cpu(ipart)) + 1
  end do

  ! Step 3: Exchange counts (small — ALLTOALL is fine)
  call MPI_ALLTOALL(nsend, 1, MPI_INTEGER, nrecv, 1, MPI_INTEGER, &
       MPI_COMM_WORLD, info)

  npart_new = sum(nrecv)
  if(npart_new > npartmax) then
     if(cosmo.and.pic.and.npartmax_auto)then
        call grow_particle_bundle(npart_new)
     else
        write(*,*) 'ERROR redistribute: npart_new > npartmax', npart_new, npartmax, myid
        call MPI_ABORT(MPI_COMM_WORLD, 1, info)
     endif
  end if

  ! Estimate the complete particle record size.  The chosen backend is reused
  ! for every property so integer IDs/species tags remain aligned with phase
  ! space data even when k-section routing is selected.
  record_bytes = 8*(2*ndim+1) + 8 + 4 + 1
#ifdef OUTPUT_PARTICLE_POTENTIAL
  record_bytes = record_bytes + 8
#endif
  if(star .or. sink) record_bytes = record_bytes + 8*(4+merge(1,0,metal))
  if(use_adm) record_bytes = record_bytes + 16
  call choose_exchange_backend(nsend, nrecv, record_bytes, exchange_backend, 'particles')

  ! Step 4: Compute displacements
  sdispls(1) = 0
  rdispls(1) = 0
  do icpu = 2, ncpu
     sdispls(icpu) = sdispls(icpu-1) + nsend(icpu-1)
     rdispls(icpu) = rdispls(icpu-1) + nrecv(icpu-1)
  end do

  ! Step 5: Create sort index (partition particles by target CPU)
  allocate(sort_index(max(nsource,1)))
  offsets = sdispls
  do ipart = 1, nsource
     icpu = target_cpu(ipart)
     offsets(icpu) = offsets(icpu) + 1
     sort_index(offsets(icpu)) = source_index(ipart)
  end do
  deallocate(target_cpu)

  ! Step 6: Exchange each property using the common adaptive backend.

  ! --- xp (ndim dimensions) ---
  allocate(sendbuf_dp(max(nsource,1)))
  allocate(recvbuf_dp(max(npart_new,1)))
  do idim = 1, ndim
     itag = 800 + idim
     do i = 1, nsource
        sendbuf_dp(i) = xp(sort_index(i), idim)
     end do
     call exchange_dp_sorted(sendbuf_dp, recvbuf_dp, nsend, nrecv, &
          sdispls, rdispls, exchange_backend, itag)
     xp(1:npart_new, idim) = recvbuf_dp(1:npart_new)
  end do

  ! --- vp (ndim dimensions) ---
  do idim = 1, ndim
     itag = 810 + idim
     do i = 1, nsource
        sendbuf_dp(i) = vp(sort_index(i), idim)
     end do
     call exchange_dp_sorted(sendbuf_dp, recvbuf_dp, nsend, nrecv, &
          sdispls, rdispls, exchange_backend, itag)
     vp(1:npart_new, idim) = recvbuf_dp(1:npart_new)
  end do

  ! --- mp ---
  itag = 820
  do i = 1, nsource
     sendbuf_dp(i) = mp(sort_index(i))
  end do
  call exchange_dp_sorted(sendbuf_dp, recvbuf_dp, nsend, nrecv, &
       sdispls, rdispls, exchange_backend, itag)
  mp(1:npart_new) = recvbuf_dp(1:npart_new)

  ! --- idp (integer(i8b)) ---
  itag = 821
  allocate(sendbuf_i8(max(nsource,1)))
  allocate(recvbuf_i8(max(npart_new,1)))
  do i = 1, nsource
     sendbuf_i8(i) = idp(sort_index(i))
  end do
  call exchange_i8_sorted(sendbuf_i8, recvbuf_i8, nsend, nrecv, &
       sdispls, rdispls, exchange_backend, itag)
  idp(1:npart_new) = recvbuf_i8(1:npart_new)
  deallocate(sendbuf_i8, recvbuf_i8)

  ! --- levelp (integer) ---
  itag = 822
  allocate(sendbuf_int(max(nsource,1)))
  allocate(recvbuf_int(max(npart_new,1)))
  do i = 1, nsource
     sendbuf_int(i) = levelp(sort_index(i))
  end do
  ! Clear only the old occupied slots.  The dense receive set below becomes
  ! 1:npart_new, after which init_tree recreates the particle free list.
  do i=1,nsource; levelp(source_index(i))=0; end do
  call exchange_int_sorted(sendbuf_int, recvbuf_int, nsend, nrecv, &
       sdispls, rdispls, exchange_backend, itag)
  levelp(1:npart_new) = recvbuf_int(1:npart_new)
  deallocate(sendbuf_int, recvbuf_int)

  ! --- ptypep (integer(kind=1)) ---
  itag = 823
  allocate(sendbuf_i1(max(nsource,1)))
  allocate(recvbuf_i1(max(npart_new,1)))
  do i = 1, nsource
     sendbuf_i1(i) = ptypep(sort_index(i))
  end do
  call exchange_i1_sorted(sendbuf_i1, recvbuf_i1, nsend, nrecv, &
       sdispls, rdispls, exchange_backend, itag)
  ptypep(1:npart_new) = recvbuf_i1(1:npart_new)
  deallocate(sendbuf_i1, recvbuf_i1)

  ! --- Star/sink properties ---
  if(star .or. sink) then
     ! tp
     itag = 830
     do i = 1, nsource
        sendbuf_dp(i) = tp(sort_index(i))
     end do
     call exchange_dp_sorted(sendbuf_dp, recvbuf_dp, nsend, nrecv, &
          sdispls, rdispls, exchange_backend, itag)
     tp(1:npart_new) = recvbuf_dp(1:npart_new)

     ! zp (if metal)
     if(metal) then
        itag = 831
        do i = 1, nsource
           sendbuf_dp(i) = zp(sort_index(i))
        end do
        call exchange_dp_sorted(sendbuf_dp, recvbuf_dp, nsend, nrecv, &
             sdispls, rdispls, exchange_backend, itag)
        zp(1:npart_new) = recvbuf_dp(1:npart_new)
     end if

     ! tpp
     itag = 832
     do i = 1, nsource
        sendbuf_dp(i) = tpp(sort_index(i))
     end do
     call exchange_dp_sorted(sendbuf_dp, recvbuf_dp, nsend, nrecv, &
          sdispls, rdispls, exchange_backend, itag)
     tpp(1:npart_new) = recvbuf_dp(1:npart_new)

     ! mp0
     itag = 833
     do i = 1, nsource
        sendbuf_dp(i) = mp0(sort_index(i))
     end do
     call exchange_dp_sorted(sendbuf_dp, recvbuf_dp, nsend, nrecv, &
          sdispls, rdispls, exchange_backend, itag)
     mp0(1:npart_new) = recvbuf_dp(1:npart_new)

     ! indtab
     itag = 834
     do i = 1, nsource
        sendbuf_dp(i) = indtab(sort_index(i))
     end do
     call exchange_dp_sorted(sendbuf_dp, recvbuf_dp, nsend, nrecv, &
          sdispls, rdispls, exchange_backend, itag)
     indtab(1:npart_new) = recvbuf_dp(1:npart_new)
  end if

  ! Model-specific particle state uses the same permutation/backend.  SIDM's
  ! internal state is carried by ptypep above; atomic-DM has two extra fields.
  if(use_adm) then
     itag = 840
     do i = 1, nsource; sendbuf_dp(i) = edp(sort_index(i)); end do
     call exchange_dp_sorted(sendbuf_dp, recvbuf_dp, nsend, nrecv, &
          sdispls, rdispls, exchange_backend, itag)
     edp(1:npart_new) = recvbuf_dp(1:npart_new)

     itag = 841
     do i = 1, nsource; sendbuf_dp(i) = xh2p(sort_index(i)); end do
     call exchange_dp_sorted(sendbuf_dp, recvbuf_dp, nsend, nrecv, &
          sdispls, rdispls, exchange_backend, itag)
     xh2p(1:npart_new) = recvbuf_dp(1:npart_new)
  end if

#ifdef OUTPUT_PARTICLE_POTENTIAL
  itag = 842
  do i = 1, nsource; sendbuf_dp(i) = ptcl_phi(sort_index(i)); end do
  call exchange_dp_sorted(sendbuf_dp, recvbuf_dp, nsend, nrecv, &
       sdispls, rdispls, exchange_backend, itag)
  ptcl_phi(1:npart_new) = recvbuf_dp(1:npart_new)
#endif

  deallocate(sendbuf_dp, recvbuf_dp, sort_index, source_index)

  nlocal = nsend(myid)
  npart = npart_new
  if(myid==1) write(*,'(A,I12,A,I12)') &
       ' Particle redistribution done. local_kept=', nlocal, ' total=', npart_new

end subroutine redistribute_particles_by_position
!################################################################

#define TIME_START(cs) call SYSTEM_CLOCK(COUNT=cs)
#define TIME_END(ce) call SYSTEM_CLOCK(COUNT=ce)
#define TIME_SPENT(cs,ce,cr) REAL((ce-cs)/cr)
subroutine load_gadget
  ! Gadget type 1 and type 2 are both collisionless FAM_DM here.  Type 2
  ! supplies the low-mass X component in the Paper-Ib bounded species test.
  use amr_commons
  use pm_commons
  use gadgetreadfilemod
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif

  logical::ok
  TYPE(gadgetheadertype) :: gadgetheader
  integer::numfiles
  integer::ifile
  real(dp),dimension(1:nvector,1:3)::xx_dp
  real, dimension(:, :), allocatable:: pos, vel
  real(dp),dimension(2)::massparticles
  integer(kind=8),dimension(2)::allparticles
  real(dp)::totalmass
  integer(i8b) :: tmp_long
  integer(i8b), dimension(:), allocatable:: ids  
  integer::nparticles,nparticles_type1,arraysize
  integer::i, icpu, ipart, info, np, start
  integer(i8b),dimension(1:ncpu)::npart_cpu,npart_all
  character(LEN=256)::filename
  integer ,dimension(1:nvector)::cc
  integer :: clock_start, clock_end, clock_rate
  integer :: mpi_cs, mpi_ce
  real:: gadgetvfact
  ! Local particle count
  ipart=0
  call SYSTEM_CLOCK(COUNT_RATE=clock_rate)

  if(TRIM(initfile(levelmin)).NE.' ')then
     filename=TRIM(initfile(levelmin))
     ! read first header to get information
     call gadgetreadheader(filename, 0, gadgetheader, ok)
     if(.not.ok) call clean_stop
     numfiles = gadgetheader%numfiles
     gadgetvfact = SQRT(aexp) / gadgetheader%boxsize * aexp / 100.
#ifndef LONGINT
     allparticles(1)=int(gadgetheader%nparttotal(2),kind=8)
     allparticles(2)=int(gadgetheader%nparttotal(3),kind=8)
#else
     allparticles(1)=int(gadgetheader%nparttotal(2),kind=8) &
          & +int(gadgetheader%totalhighword(2),kind=8)*4294967296_8 !2^32
     allparticles(2)=int(gadgetheader%nparttotal(3),kind=8) &
          & +int(gadgetheader%totalhighword(3),kind=8)*4294967296_8 !2^32
#endif
     totalmass=dble(allparticles(1))*gadgetheader%mass(2) &
          & +dble(allparticles(2))*gadgetheader%mass(3)
     if(totalmass<=0d0)then
        write(*,*) 'Invalid total collisionless mass in Gadget header'
        call clean_stop
     endif
     massparticles(1)=gadgetheader%mass(2)/totalmass
     massparticles(2)=gadgetheader%mass(3)/totalmass
     do ifile=0,numfiles-1
        call gadgetreadheader(filename, ifile, gadgetheader, ok)
        nparticles_type1 = gadgetheader%npart(2)
        nparticles = nparticles_type1+gadgetheader%npart(3)
        allocate(pos(3,nparticles))
        allocate(vel(3,nparticles))
        allocate(ids(nparticles))
        TIME_START(clock_start)
        call gadgetreadfile(filename,ifile,gadgetheader, pos, vel, ids)
        TIME_END(clock_end)
        if(debug) write(*,*) myid, ':Read ', nparticles, ' from gadget file ', ifile, ' in ', &
        TIME_SPENT(clock_start, clock_end, clock_rate)
        start = 1
        TIME_START(clock_start)
#ifndef WITHOUTMPI
        do i=1,nparticles
           xx_dp(1,1) = pos(1,i)/gadgetheader%boxsize
           xx_dp(1,2) = pos(2,i)/gadgetheader%boxsize
           xx_dp(1,3) = pos(3,i)/gadgetheader%boxsize
           call cmp_cpumap(xx_dp,cc,1)
           if(cc(1)==myid)then
#endif
              ipart=ipart+1
              if (ipart .ge. size(mp)) then
                 if(cosmo.and.pic.and.npartmax_auto)then
                    call grow_particle_bundle(ipart+1)
                 else
                    write(*,*) "For ", myid, ipart, " exceeds ", size(mp)
                    call clean_stop
                 endif
              end if
              xp(ipart,1:3)=xx_dp(1,1:3)
              vp(ipart,1)  =vel(1, i) * gadgetvfact
              vp(ipart,2)  =vel(2, i) * gadgetvfact
              vp(ipart,3)  =vel(3, i) * gadgetvfact
              if(i<=nparticles_type1)then
                 mp(ipart)=massparticles(1)
              else
                 mp(ipart)=massparticles(2)
              endif
              levelp(ipart)=levelmin
              idp(ipart)   =ids(i)
#ifndef WITHOUTMPI
            endif
        enddo
        TIME_END(clock_end)
        if(debug) write(*,*) myid, ':Processed ', nparticles, ' in ',&
             &  TIME_SPENT(clock_start, clock_end, clock_rate), " ipart now ", ipart
#endif
        deallocate(pos,vel,ids)
     end do

  end if
  npart=ipart

  !has to be added because we don't track clouds and can't retrieve DM numbers from the total
#ifndef LONGINT
  call MPI_ALLREDUCE(npart,nDM,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#else
  tmp_long=npart
  call MPI_ALLREDUCE(tmp_long,nDM,1,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,info)
#endif

  ! Compute total number of particleclock_rate
  npart_cpu=0; npart_all=0
  npart_cpu(myid)=npart
#ifndef WITHOUTMPI
#ifndef LONGINT
  call MPI_ALLREDUCE(npart_cpu,npart_all,ncpu,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#else
  call MPI_ALLREDUCE(npart_cpu,npart_all,ncpu,MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,info)
#endif
  npart_cpu(1)=npart_all(1)
#endif
  do icpu=2,ncpu
     npart_cpu(icpu)=npart_cpu(icpu-1)+npart_all(icpu)
  end do
  write(*,*)'npart=',npart,'/',npartmax

end subroutine load_gadget
