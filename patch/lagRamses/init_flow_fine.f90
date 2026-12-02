!################################################################
!################################################################
!################################################################
!################################################################
subroutine init_flow  
  use amr_commons
  use hydro_commons, ONLY: nvar_all, uold
  implicit none

  integer::ilevel,ivar
  
  if(verbose)write(*,*)'Entering init_flow'
  do ilevel=nlevelmax,1,-1
     if(ilevel>=levelmin)call init_flow_fine(ilevel)
     call upload_fine(ilevel)
     do ivar=1,nvar_all
        call make_virtual_fine_dp(uold(1,ivar),ilevel)
     end do
     if(simple_boundary)call make_boundary_hydro(ilevel)
  end do
  if(verbose)write(*,*)'Complete init_flow'

end subroutine init_flow
!################################################################
!################################################################
!################################################################
!################################################################
subroutine init_flow_fine(ilevel)
#ifdef PHASE0_STELLAR_ENRICHMENT
  use stellar_enrichment_config, only: use_channel_resolved_feedback,elem_h,elem_he
#endif
#ifdef DUST_DYNAMICS
  use dust_phase_state, only: dust_phase_comoving
#endif
  use amr_commons
  use hydro_commons
  use cooling_module
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel
  
  integer::i,icell,igrid,ncache,ngrid,ilun
  integer::ind,idim,ivar,ix,iy,iz,nx_loc
  integer::i1,i2,i3,i1_min,i1_max,i2_min,i2_max,i3_min,i3_max
  integer::buf_count,info,nvar_in
  integer(kind=4)::header_record_bytes
  integer(kind=8)::byte_pos,hdr_bytes,plane_bytes
  integer ,dimension(1:nvector),save::ind_grid,ind_cell

  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(dp)::dx,rr,vx,vy,vz,ek,ei,pp,xx1,xx2,xx3,dx_loc,scale,xval
  real(dp),dimension(1:3)::skip_loc
  real(dp),dimension(1:twotondim,1:3)::xc
  real(dp),dimension(1:nvector)       ,save::vv
  real(dp),dimension(1:nvector,1:ndim),save::xx
  real(dp),dimension(1:nvector,1:nvar_all),save::uu

  real(dp),allocatable,dimension(:,:,:)::init_array
  real(kind=4),allocatable,dimension(:,:)  ::init_plane

  logical::error,ok_file1,ok_file2,ok_file3,ok_file,ok_velb,ok_velc
  logical::void_web_use_velc_ic
  character(LEN=80)::filename
  character(LEN=5)::nchar,ncharvar

  integer,parameter::tag=1107
  integer::dummy_io,info2
  integer::density_diag_status
  ! Rows are active and leaf cells. Columns are floored, nonpositive and nonfinite.
  integer,parameter::diag_floor=1,diag_nonpositive=2,diag_nonfinite=3
  integer(kind=8)::density_counts_local(2,3),density_counts_global(2,3)
  real(dp)::density_min_local,density_min_global,density_floor_value
  real(dp)::density_added_local(2),density_added_global(2),density_added,cell_volume
  integer(kind=8)::leaf_cell
  logical,save::density_diag_checked=.false.,density_diag_enabled=.false.
  character(len=8)::density_diag_env
  
  integer::dum,ielt!,iHydrogen,iHelium
  character(LEN=1)::a1
  character(LEN=2)::nelt_str
  character(LEN=3),allocatable,dimension(:) ::elem_list_local
  character(LEN=11)::format_string

  if(numbtot(1,ilevel)==0)return
  if(.not.density_diag_checked)then
     density_diag_env=''
     call get_environment_variable('RAR_IC_DENSITY_DIAGNOSTICS',density_diag_env, &
          & status=density_diag_status)
     density_diag_enabled=(density_diag_status==0.and.trim(density_diag_env)=='1')
     density_diag_checked=.true.
  endif
  if(verbose)write(*,111)ilevel

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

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
  
  ! Local constants
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale
  ncache=active(ilevel)%ngrid


  !---------------------------------------------
  ! Get index of hydrogen and helium in gas grid
  !---------------------------------------------

  ! The yield table only supplies the chemistry element ordering (H/He slots).
  ! When it is absent (no metal/chemistry run, e.g. void zoom), do NOT abort
  ! with a Fortran "file name specification error" -- just skip it. iHydrogen/
  ! iHelium stay -1 and the H/He default-abundance lines below are no-ops.
  iHydrogen=-1
  iHelium=-1
#ifdef PHASE0_STELLAR_ENRICHMENT
  if(use_channel_resolved_feedback())then
     ! Native element ordering is owned by the compiled enrichment contract,
     ! not by an optional, unrelated legacy text yield table.
     iHydrogen=ichem+elem_h-1
     iHelium=ichem+elem_he-1
  else
#endif
  inquire(file=trim(yieldtablefilename),exist=ok_file)
  if(ok_file)then
     open(34,file=trim(yieldtablefilename),status='old', form='formatted')
     read(34,'(a8,I10)')a1,dum
     read(34,'(a8,I10)')a1,dum
     read(34,'(a11,I10)')a1,nelt
     ! This record contains nelt element names, not the preceding table count.
     allocate(elem_list_local(nelt))
     write(nelt_str,'(I2.2)') nelt
     if(nelt.gt.0)then
        format_string = '(a15,'//trim(nelt_str)//'a3)'
     else
        format_string = '(a15)'
     endif
     read(34,format_string)a1,elem_list_local
     close(34)
     do ielt=1,nelt
        if(elem_list_local(ielt)=='H')  iHydrogen=ichem+ielt-1
        if(elem_list_local(ielt)=='He') iHelium=ichem+ielt-1
     enddo
  endif
#ifdef PHASE0_STELLAR_ENRICHMENT
  endif
#endif

  !--------------------------------------
  ! Compute initial conditions from files
  !--------------------------------------
  filename=TRIM(initfile(ilevel))//'/ic_d'
  INQUIRE(file=filename,exist=ok_file1)
  void_web_use_velc_ic=.false.
  if(multiple)then
     filename=TRIM(initfile(ilevel))//'/dir_deltab/ic_deltab.00001'
     INQUIRE(file=filename,exist=ok_file2)
     if(void_web_refine)then
        ! A V-web update needs a non-zero initial gas velocity.  Prefer the
        ! two-fluid baryon field; only this opt-in void mode may fall back to
        ! the conventional single-fluid CDM field.
        filename=TRIM(initfile(ilevel))//'/dir_velbx/ic_velbx.00001'
        INQUIRE(file=filename,exist=ok_velb)
        filename=TRIM(initfile(ilevel))//'/dir_velby/ic_velby.00001'
        INQUIRE(file=filename,exist=ok_file3)
        ok_velb=ok_velb.and.ok_file3
        filename=TRIM(initfile(ilevel))//'/dir_velbz/ic_velbz.00001'
        INQUIRE(file=filename,exist=ok_file3)
        ok_velb=ok_velb.and.ok_file3
        if(.not.ok_velb)then
           filename=TRIM(initfile(ilevel))//'/dir_velcx/ic_velcx.00001'
           INQUIRE(file=filename,exist=ok_velc)
           filename=TRIM(initfile(ilevel))//'/dir_velcy/ic_velcy.00001'
           INQUIRE(file=filename,exist=ok_file3)
           ok_velc=ok_velc.and.ok_file3
           filename=TRIM(initfile(ilevel))//'/dir_velcz/ic_velcz.00001'
           INQUIRE(file=filename,exist=ok_file3)
           ok_velc=ok_velc.and.ok_file3
           if(.not.ok_velc)then
              if(myid==1)write(*,*)'void_web_refine requires ic_velb* or ic_velc*'
              call clean_stop
           endif
           void_web_use_velc_ic=.true.
        endif
     endif
  else
     filename=TRIM(initfile(ilevel))//'/ic_deltab'
     INQUIRE(file=filename,exist=ok_file2)
     if(void_web_refine)then
        filename=TRIM(initfile(ilevel))//'/ic_velbx'
        INQUIRE(file=filename,exist=ok_velb)
        filename=TRIM(initfile(ilevel))//'/ic_velby'
        INQUIRE(file=filename,exist=ok_file3)
        ok_velb=ok_velb.and.ok_file3
        filename=TRIM(initfile(ilevel))//'/ic_velbz'
        INQUIRE(file=filename,exist=ok_file3)
        ok_velb=ok_velb.and.ok_file3
        if(.not.ok_velb)then
           filename=TRIM(initfile(ilevel))//'/ic_velcx'
           INQUIRE(file=filename,exist=ok_velc)
           filename=TRIM(initfile(ilevel))//'/ic_velcy'
           INQUIRE(file=filename,exist=ok_file3)
           ok_velc=ok_velc.and.ok_file3
           filename=TRIM(initfile(ilevel))//'/ic_velcz'
           INQUIRE(file=filename,exist=ok_file3)
           ok_velc=ok_velc.and.ok_file3
           if(.not.ok_velc)then
              if(myid==1)write(*,*)'void_web_refine requires ic_velb* or ic_velc*'
              call clean_stop
           endif
           void_web_use_velc_ic=.true.
        endif
     endif
  endif
  if(void_web_refine.and.void_web_use_velc_ic.and.myid==1)then
     write(*,*)'void_web_refine: ic_velb* absent; using ic_velc* for initial gas velocity'
     write(*,*)'void_web_refine: this is a single-fluid IC approximation'
  endif
  ok_file = ok_file1 .or. ok_file2
  if(ok_file)then

     !-------------------------------------------------------------------------
     ! First step: compute level boundaries in terms of initial condition array
     !-------------------------------------------------------------------------
     if(ncache>0)then
     i1_min=n1(ilevel)+1; i1_max=0
     i2_min=n2(ilevel)+1; i2_max=0
     i3_min=n3(ilevel)+1; i3_max=0
     do ind=1,twotondim           
        do i=1,ncache
           igrid=active(ilevel)%igrid(i)
           xx1=xg(igrid,1)+xc(ind,1)-skip_loc(1)
           xx1=(xx1*(dxini(ilevel)/dx)-xoff1(ilevel))/dxini(ilevel)
           xx2=xg(igrid,2)+xc(ind,2)-skip_loc(2)
           xx2=(xx2*(dxini(ilevel)/dx)-xoff2(ilevel))/dxini(ilevel)
           xx3=xg(igrid,3)+xc(ind,3)-skip_loc(3)
           xx3=(xx3*(dxini(ilevel)/dx)-xoff3(ilevel))/dxini(ilevel)
           i1_min=MIN(i1_min,int(xx1)+1)
           i1_max=MAX(i1_max,int(xx1)+1)
           i2_min=MIN(i2_min,int(xx2)+1)
           i2_max=MAX(i2_max,int(xx2)+1)
           i3_min=MIN(i3_min,int(xx3)+1)
           i3_max=MAX(i3_max,int(xx3)+1)
        end do
     end do
     error=.false.
     if(i1_min<1.or.i1_max>n1(ilevel))error=.true.
     if(i2_min<1.or.i2_max>n2(ilevel))error=.true.
     if(i3_min<1.or.i3_max>n3(ilevel))error=.true.
     if(error) then
        write(*,*)'Some grid are outside initial conditions sub-volume'
        write(*,*)'for ilevel=',ilevel
        write(*,*)i1_min,i1_max
        write(*,*)i2_min,i2_max
        write(*,*)i3_min,i3_max
        write(*,*)n1(ilevel),n2(ilevel),n3(ilevel)
!jhshin1
!        call clean_stop
!jhshin2
     end if
     endif

     !-----------------------------------------
     ! Second step: read initial condition file
     !-----------------------------------------
     ! Allocate initial conditions array
     !
     ! INCREMENTAL i3-SLAB READ (OOM fix, mirrors init_part). The Hilbert
     ! sub-domain of a rank touching scattered void cells spans the whole union
     ! bounding box; allocating init_array over the full (i1_min..i1_max,
     ! i2_min..i2_max,i3_min..i3_max) costs 8 B/cell (~0.39 GB for a 364^3 union
     ! per rank) even though almost all of it is masked background. We walk i3 in
     ! slabs of NSLAB3 planes; per slab we (re-)read each ivar's planes into a
     ! slab-sized init_array and scatter only the cells whose i3 falls in the
     ! slab. Output (uold) is bit-identical to the original full-bbox code
     ! because every cell is scattered exactly once, with the same value.
     allocate(init_plane(1:n1(ilevel),1:n2(ilevel)))
     block
       integer::nslab3,k0,k1
       if(ncache>0)then
          nslab3=max(1, 32*1024*1024 / max(1,(i1_max-i1_min+1)*(i2_max-i2_min+1)*8))
          nslab3=min(nslab3, i3_max-i3_min+1)
       else
          ! Empty rank: run the ivar loop exactly once (one slab) so the
          ! multiple-IC MPI token chain is preserved; all slab allocation and
          ! scatter is guarded by ncache>0 and is skipped.
          nslab3=1; i3_min=1; i3_max=1
       endif

     do k0=i3_min,i3_max,nslab3
        k1=min(k0+nslab3-1,i3_max)
        if(ncache>0)allocate(init_array(i1_min:i1_max,i2_min:i2_max,k0:k1))
     ! Loop over input variables
     do ivar=1,nvar
#ifdef SOLVERmhd
        if(ivar>=6.and.ivar<=8)cycle
#endif
        if(cosmo)then
           ! Read baryons initial overdensity and displacement at a=aexp
           if(multiple)then
              call title(myid,nchar)
              if(ivar==1)filename=TRIM(initfile(ilevel))//'/dir_deltab/ic_deltab.'//TRIM(nchar)
              if(void_web_refine)then
                 if(void_web_use_velc_ic)then
                    if(ivar==2)filename=TRIM(initfile(ilevel))//'/dir_velcx/ic_velcx.'//TRIM(nchar)
                    if(ivar==3)filename=TRIM(initfile(ilevel))//'/dir_velcy/ic_velcy.'//TRIM(nchar)
                    if(ivar==4)filename=TRIM(initfile(ilevel))//'/dir_velcz/ic_velcz.'//TRIM(nchar)
                 else
                    if(ivar==2)filename=TRIM(initfile(ilevel))//'/dir_velbx/ic_velbx.'//TRIM(nchar)
                    if(ivar==3)filename=TRIM(initfile(ilevel))//'/dir_velby/ic_velby.'//TRIM(nchar)
                    if(ivar==4)filename=TRIM(initfile(ilevel))//'/dir_velbz/ic_velbz.'//TRIM(nchar)
                 endif
              else
                 if(ivar==2)filename=TRIM(initfile(ilevel))//'/dir_velcx/ic_velbx.'//TRIM(nchar)
                 if(ivar==3)filename=TRIM(initfile(ilevel))//'/dir_velcy/ic_velby.'//TRIM(nchar)
                 if(ivar==4)filename=TRIM(initfile(ilevel))//'/dir_velcz/ic_velbz.'//TRIM(nchar)
              endif
              if(ivar==5)filename=TRIM(initfile(ilevel))//'/dir_tempb/ic_tempb.'//TRIM(nchar)
           else
              if(ivar==1)filename=TRIM(initfile(ilevel))//'/ic_deltab'
              if(void_web_refine.and.void_web_use_velc_ic)then
                 if(ivar==2)filename=TRIM(initfile(ilevel))//'/ic_velcx'
                 if(ivar==3)filename=TRIM(initfile(ilevel))//'/ic_velcy'
                 if(ivar==4)filename=TRIM(initfile(ilevel))//'/ic_velcz'
              else
                 if(ivar==2)filename=TRIM(initfile(ilevel))//'/ic_velbx'
                 if(ivar==3)filename=TRIM(initfile(ilevel))//'/ic_velby'
                 if(ivar==4)filename=TRIM(initfile(ilevel))//'/ic_velbz'
              endif
              if(ivar==5)filename=TRIM(initfile(ilevel))//'/ic_tempb'
           endif
        else
           ! Read primitive variables
           if(ivar==1)filename=TRIM(initfile(ilevel))//'/ic_d'
           if(ivar==2)filename=TRIM(initfile(ilevel))//'/ic_u'
           if(ivar==3)filename=TRIM(initfile(ilevel))//'/ic_v'
           if(ivar==4)filename=TRIM(initfile(ilevel))//'/ic_w'
           if(ivar==5)filename=TRIM(initfile(ilevel))//'/ic_p'
        endif
        call title(ivar,ncharvar)
        if(ivar>5)then
           call title(ivar-nhydro,ncharvar)
           filename=TRIM(initfile(ilevel))//'/ic_pvar_'//TRIM(ncharvar)
        endif

        INQUIRE(file=filename,exist=ok_file3)
        if(ok_file3)then
           ! Reading the existing file
           if(myid==1.and.k0==i3_min)write(*,*)'Reading file '//TRIM(filename)
           if(multiple)then
              ilun=ncpu+myid+10

              ! Wait for the token
#ifndef WITHOUTMPI
              if(IOGROUPSIZE>0) then
                 if (mod(myid-1,IOGROUPSIZE)/=0) then
                    call MPI_RECV(dummy_io,1,MPI_INTEGER,myid-1-1,tag,&
                         & MPI_COMM_WORLD,MPI_STATUS_IGNORE,info2)
                 end if
              endif
#endif

              open(ilun,file=filename,form='unformatted')
              rewind ilun
              read(ilun) ! skip first line
              do i3=1,n3(ilevel)
                 read(ilun) ((init_plane(i1,i2),i1=1,n1(ilevel)),i2=1,n2(ilevel))
                 if(ncache>0)then
                    if(i3.ge.k0.and.i3.le.k1)then
                       init_array(i1_min:i1_max,i2_min:i2_max,i3) = &
                            & init_plane(i1_min:i1_max,i2_min:i2_max)
                    end if
                 endif
              end do
              close(ilun)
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
           else
              if(ncache>0)then
                 ! Stream access: jump directly to this slab's planes
                 ! Clamp to valid IC sub-grid range for zoom-in ICs
                 init_array=0d0
                 open(10,file=filename,access='stream',form='unformatted',status='old')
                 ! GRAFIC headers can include the omega_b extension (48,
                 ! not 44 payload bytes). Derive the slab offset from the
                 ! record marker rather than shifting every density plane.
                 read(10,pos=1)header_record_bytes
                 if(header_record_bytes/=44.and.header_record_bytes/=48)then
                    write(*,*)'ERROR: unsupported GRAFIC header size ',header_record_bytes
                    call clean_stop
                 endif
                 hdr_bytes = int(header_record_bytes,8)+8_8
                 plane_bytes = int(n1(ilevel),8) * int(n2(ilevel),8) * 4_8 + 8_8
                 do i3=max(1,k0),min(n3(ilevel),k1)
                    byte_pos = hdr_bytes + int(i3-1,8)*plane_bytes + 5_8
                    read(10, pos=byte_pos) ((init_plane(i1,i2),i1=1,n1(ilevel)),i2=1,n2(ilevel))
                    init_array(max(1,i1_min):min(n1(ilevel),i1_max),max(1,i2_min):min(n2(ilevel),i2_max),i3) = &
                         & init_plane(max(1,i1_min):min(n1(ilevel),i1_max),max(1,i2_min):min(n2(ilevel),i2_max))
                 end do
                 close(10)
              endif
           endif
        else
           ! If file doesn't exist, initialize variable to default value
           ! In most cases, this is zero (you can change that if necessary)
           if(myid==1.and.k0==i3_min)write(*,*)'File '//TRIM(filename)//' not found'
           if(myid==1.and.k0==i3_min)write(*,*)'Initialize corresponding variable to default value'
           if(ncache>0)then
              init_array=0d0
              ! Default value for metals
              if(cosmo.and.ivar==imetal.and.metal)init_array=z_ave*0.02 ! from solar units - not sure why this is here
              ! Initialize imetal and hydrogen values

              if(cosmo.and.ivar==imetal)init_array=1d-50 ! Setting this as a floor value for metallicity
              if(cosmo.and.ivar==iHydrogen)init_array=0.76 ! Set the initial H abundance
              if(cosmo.and.ivar==iHelium)init_array=0.24 ! Set the initial He abundance

              ! Default value for ionization fraction
              if(cosmo)xval=sqrt(omega_m)/(h0/100.*omega_b) ! From the book of Peebles p. 173
              if(cosmo.and.ivar==ixion.and.aton)init_array=1.2d-5*xval
           endif
        endif

        if(ncache>0)then

        ! For cosmo runs, rescale initial conditions to code units
        if(cosmo)then
           ! Compute approximate average temperature in K
           if(.not. cooling)T2_start=1.356d-2/aexp**2
           if(ivar==1)init_array=(1.0+dfact(ilevel)*init_array)*omega_b/omega_m
           if(ivar==2)init_array=dfact(ilevel)*vfact(1)*dx_loc/dxini(ilevel)*init_array/vfact(ilevel)
           if(ivar==3)init_array=dfact(ilevel)*vfact(1)*dx_loc/dxini(ilevel)*init_array/vfact(ilevel)
           if(ivar==4)init_array=dfact(ilevel)*vfact(1)*dx_loc/dxini(ilevel)*init_array/vfact(ilevel)
           if(ivar==ndim+2)init_array=(1.0+init_array)*T2_start/scale_T2
        endif

        ! Loop over cells; scatter only the cells whose i3 lies in this slab.
        do ind=1,twotondim
           do i=1,ncache
              igrid=active(ilevel)%igrid(i)
              icell=ICELL_OF(igrid,ind)
              xx1=xg(igrid,1)+xc(ind,1)-skip_loc(1)
              xx1=(xx1*(dxini(ilevel)/dx)-xoff1(ilevel))/dxini(ilevel)
              xx2=xg(igrid,2)+xc(ind,2)-skip_loc(2)
              xx2=(xx2*(dxini(ilevel)/dx)-xoff2(ilevel))/dxini(ilevel)
              xx3=xg(igrid,3)+xc(ind,3)-skip_loc(3)
              xx3=(xx3*(dxini(ilevel)/dx)-xoff3(ilevel))/dxini(ilevel)
              i1=int(xx1)+1
              i2=int(xx2)+1
              i3=int(xx3)+1
              if(i3.ge.k0.and.i3.le.k1)then
                 ! Scatter to corresponding primitive variable
                 uold(icell,ivar)=init_array(i1,i2,i3)
              end if
           end do
        end do
        ! End loop over cells
        endif
     end do
     ! End loop over input variables

     ! Deallocate this slab's initial conditions array
     if(ncache>0)deallocate(init_array)
     end do
     ! End loop over i3 slabs
     end block

     deallocate(init_plane)

     !----------------------------------------------------------------
     ! For cosmology runs: compute pressure, prevent negative density
     !----------------------------------------------------------------
     if(cosmo)then
        density_counts_local=0_8
        density_min_local=huge(1.0d0)
        density_floor_value=0.1*omega_b/omega_m
        density_added_local=0.0d0
        ! Loop over grids by vector sweeps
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
              ! Prevent negative density
              do i=1,ngrid
                 if(density_diag_enabled)then
                    rr=uold(ind_cell(i),1)
                    leaf_cell=merge(1_8,0_8,son(ind_cell(i))==0)
                    if(ieee_is_finite(rr))then
                       density_min_local=min(density_min_local,rr)
                       if(rr<=0.0d0)then
                          density_counts_local(:,diag_nonpositive)=density_counts_local(:,diag_nonpositive)+[1_8,leaf_cell]
                       endif
                       if(rr<density_floor_value)then
                          density_counts_local(:,diag_floor)=density_counts_local(:,diag_floor)+[1_8,leaf_cell]
                          density_added=density_floor_value-rr
                          density_added_local=density_added_local+[density_added,density_added*leaf_cell]
                       endif
                    else
                       density_counts_local(:,diag_nonfinite)=density_counts_local(:,diag_nonfinite)+[1_8,leaf_cell]
                    endif
                 endif
                 rr=max(uold(ind_cell(i),1),0.1*omega_b/omega_m)
                 uold(ind_cell(i),1)=rr
              end do
              ! Compute pressure from temperature and density
              do i=1,ngrid
                 uold(ind_cell(i),ndim+2)=uold(ind_cell(i),1)*uold(ind_cell(i),ndim+2)
              end do
           end do
           ! End loop over cells
        end do
        ! End loop over grids
        if(density_diag_enabled)then
#ifndef WITHOUTMPI
           call MPI_ALLREDUCE(density_counts_local,density_counts_global,size(density_counts_local), &
                & MPI_INTEGER8,MPI_SUM,MPI_COMM_WORLD,info)
           call MPI_ALLREDUCE(density_min_local,density_min_global,1, &
                & MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,info)
           call MPI_ALLREDUCE(density_added_local,density_added_global,2, &
                & MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#else
           density_counts_global=density_counts_local
           density_min_global=density_min_local
           density_added_global=density_added_local
#endif
           cell_volume=dx_loc**ndim
           if(myid==1)write(*,'(A,I0,A,ES16.8,A,ES16.8,A,ES16.8,A,I0,A,I0)') &
                & '[RAR_IC_DENSITY] level=',ilevel,' dfact=',dfact(ilevel), &
                & ' minimum=',density_min_global,' floor=',density_floor_value, &
                & ' active_floored=',density_counts_global(1,diag_floor), &
                & ' leaf_floored=',density_counts_global(2,diag_floor)
           if(myid==1)write(*,'(A,I0,4(A,I0),2(A,ES24.16))') &
                & '[RAR_IC_DENSITY_DETAIL] level=',ilevel, &
                & ' active_nonpositive=',density_counts_global(1,diag_nonpositive), &
                & ' leaf_nonpositive=',density_counts_global(2,diag_nonpositive), &
                & ' active_nonfinite=',density_counts_global(1,diag_nonfinite), &
                & ' leaf_nonfinite=',density_counts_global(2,diag_nonfinite), &
                & ' active_added_mass_code=',density_added_global(1)*cell_volume, &
                & ' leaf_added_mass_code=',density_added_global(2)*cell_volume
        endif
     end if

     !---------------------------------------------------
     ! Third step: compute initial conservative variables
     !---------------------------------------------------
     ! Loop over grids by vector sweeps
     do igrid=1,ncache,nvector
        ngrid=MIN(nvector,ncache-igrid+1)
        do i=1,ngrid
           ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
        end do
        vy=0.0
        vz=0.0
        ! Loop over cells
        do ind=1,twotondim
           ! Gather cell indices
           do i=1,ngrid
              ind_cell(i)=ICELL_OF(ind_grid(i),ind)
           end do
           ! Compute total energy density
           do i=1,ngrid
              rr=uold(ind_cell(i),1)
              vx=uold(ind_cell(i),2)
#if NDIM>1
              vy=uold(ind_cell(i),3)
#endif
#if NDIM>2
              vz=uold(ind_cell(i),4)
#endif
              pp=uold(ind_cell(i),ndim+2)
              ek=0.5d0*(vx**2+vy**2+vz**2)
              ei=pp/(gamma-1.0)
              vv(i)=ei+rr*ek
           end do
           ! Scatter to corresponding conservative variable
           do i=1,ngrid
              uold(ind_cell(i),ndim+2)=vv(i)
           end do
           ! Compute momentum density
           do ivar=1,ndim
              do i=1,ngrid
                 rr=uold(ind_cell(i),1)
                 vx=uold(ind_cell(i),ivar+1)
                 vv(i)=rr*vx
              end do
              ! Scatter to corresponding conservative variable
              do i=1,ngrid
                 uold(ind_cell(i),ivar+1)=vv(i)
              end do
           end do
#if NVAR > NDIM + 2
           ! Compute passive variable density
           do ivar=nhydro+1,nvar
              do i=1,ngrid
                 rr=uold(ind_cell(i),1)
                 uold(ind_cell(i),ivar)=rr*uold(ind_cell(i),ivar)
              end do
           enddo
#endif
        end do
        ! End loop over cells
        
     end do
     ! End loop over grids

  !-------------------------------------------------------
  ! Compute initial conditions from subroutine condinit
  !-------------------------------------------------------
  else

     ! Loop over grids by vector sweeps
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
           ! Gather cell centre positions
           do idim=1,ndim
              do i=1,ngrid
                 xx(i,idim)=xg(ind_grid(i),idim)+xc(ind,idim)
              end do
           end do
           ! Rescale position from code units to user units
           do idim=1,ndim
              do i=1,ngrid
                 xx(i,idim)=(xx(i,idim)-skip_loc(idim))*scale
              end do
           end do
           ! Call initial condition routine
           call condinit(xx,uu,dx_loc,ngrid)
           ! Scatter variables
           do ivar=1,nvar_all
              do i=1,ngrid
                 uold(ind_cell(i),ivar)=uu(i,ivar)
              end do
           end do
        end do
        ! End loop over cells
     end do
     ! End loop over grids

  end if
  
#ifdef SOLVERmhd
  ! Uniform face seed is exactly discrete-divergence-free, including AMR.
  ! Code units are explicit; no automatic physical/comoving conversion.
  if(mhd_initial_condition=='uniform')then
  do ind=1,twotondim
     do i=1,active(ilevel)%ngrid
        ivar=ICELL_OF(active(ilevel)%igrid(i),ind)
        uold(ivar,6:8)=mhd_seed
        uold(ivar,nvar+1:nvar+3)=mhd_seed
        uold(ivar,5)=uold(ivar,5)+.5d0*sum(mhd_seed**2)
     enddo
  enddo
  endif
#endif
#ifdef DUST_DYNAMICS
  if(dust_relative_motion.and.nrestart==0)then
     ! Both file-backed and condinit fresh states enter here after conversion
     ! to conserved rho/p/E and after all independent solid masses are set.
     do ind=1,twotondim
        do i=1,active(ilevel)%ngrid
           call dust_phase_comoving(uold(ICELL_OF(active(ilevel)%igrid(i),ind),:),ivar)
           if(ivar/=0)then
              write(*,*)'ERROR: relative dust co-moving initialization rejected'
              call clean_stop
           endif
        enddo
     enddo
  endif
#endif
111 format('   Entering init_flow_fine for level ',I2)

end subroutine init_flow_fine
!################################################################
!################################################################
!################################################################
!################################################################
subroutine region_condinit(x,q,dx,nn)
  use amr_parameters
  use hydro_parameters
  implicit none
  integer ::nn
  real(dp)::dx
  real(dp),dimension(1:nvector,1:nvar)::q
  real(dp),dimension(1:nvector,1:ndim)::x

  integer::i,ivar,k
  real(dp)::vol,r,xn,yn,zn,en

  ! Set some (tiny) default values in case n_region=0
  q(1:nn,1)=smallr
  q(1:nn,2)=0.0d0
#if NDIM>1
  q(1:nn,3)=0.0d0
#endif
#if NDIM>2
  q(1:nn,4)=0.0d0
#endif
  q(1:nn,ndim+2)=smallr*smallc**2/gamma
#if NVAR > NDIM + 2
  do ivar=ndim+3,nvar
     q(1:nn,ivar)=0.0d0
  end do
#endif

  ! Loop over initial conditions regions
  do k=1,nregion
     
     ! For "square" regions only:
     if(region_type(k) .eq. 'square')then
        ! Exponent of choosen norm
        en=exp_region(k)
        do i=1,nn
           ! Compute position in normalized coordinates
           xn=0.0d0; yn=0.0d0; zn=0.0d0
           xn=2.0d0*abs(x(i,1)-x_center(k))/length_x(k)
#if NDIM>1
           yn=2.0d0*abs(x(i,2)-y_center(k))/length_y(k)
#endif
#if NDIM>2
           zn=2.0d0*abs(x(i,3)-z_center(k))/length_z(k)
#endif
           ! Compute cell "radius" relative to region center
           if(exp_region(k)<10)then
              r=(xn**en+yn**en+zn**en)**(1.0/en)
           else
              r=max(xn,yn,zn)
           end if
           ! If cell lies within region,
           ! REPLACE primitive variables by region values
           if(r<1.0)then
              q(i,1)=d_region(k)
              q(i,2)=u_region(k)
#if NDIM>1
              q(i,3)=v_region(k)
#endif
#if NDIM>2
              q(i,4)=w_region(k)
#endif
              q(i,ndim+2)=p_region(k)
#if NENER>0
              do ivar=1,nener
                 q(i,nhydro+ivar)=prad_region(k,ivar)
              enddo
#endif
#if NVAR>NDIM+2+NENER
              do ivar=nhydro+1+nener,nvar
                 q(i,ivar)=var_region(k,ivar-nhydro-nener)
              end do
#endif
           end if
        end do
     end if
     
     ! For "point" regions only:
     if(region_type(k) .eq. 'point')then
        ! Volume elements
        vol=dx**ndim
        ! Compute CIC weights relative to region center
        do i=1,nn
           xn=1.0; yn=1.0; zn=1.0
           xn=max(1.0-abs(x(i,1)-x_center(k))/dx,0.0_dp)
#if NDIM>1
           yn=max(1.0-abs(x(i,2)-y_center(k))/dx,0.0_dp)
#endif
#if NDIM>2
           zn=max(1.0-abs(x(i,3)-z_center(k))/dx,0.0_dp)
#endif
           r=xn*yn*zn
           ! If cell lies within CIC cloud, 
           ! ADD to primitive variables the region values
           q(i,1)=q(i,1)+d_region(k)*r/vol
           q(i,2)=q(i,2)+u_region(k)*r
#if NDIM>1
           q(i,3)=q(i,3)+v_region(k)*r
#endif
#if NDIM>2
           q(i,4)=q(i,4)+w_region(k)*r
#endif
           q(i,ndim+2)=q(i,ndim+2)+p_region(k)*r/vol
#if NENER>0
           do ivar=1,nener
              q(i,nhydro+ivar)=q(i,nhydro+ivar)+prad_region(k,ivar)*r/vol
           enddo
#endif
#if NVAR>NDIM+2+NENER
           do ivar=nhydro+1+nener,nvar
              q(i,ivar)=var_region(k,ivar-nhydro-nener)
           end do
#endif
        end do
     end if
  end do

  return
end subroutine region_condinit
