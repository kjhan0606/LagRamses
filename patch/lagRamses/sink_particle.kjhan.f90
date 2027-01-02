!################################################################
!################################################################
!################################################################
!################################################################
subroutine create_sink
  use amr_commons
  use poisson_commons, only: qh_sink_sources,qh_fresh_sink,qh_seed_window,qh_mpi,qh_sequential_seed,qh_seed_start
  use poisson_commons, only: qh_capture_window
  use pm_commons
  use hydro_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH
  use omp_lib, only: omp_get_wtime
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  !-------------------------------------------------------------------------------
  ! Description: This subroutine create sink particle in cells where some density
  ! threshold has been crossed. It also removes from the gas the corresponding
  ! particle mass. On exit, all fluid variables in the cell are modified.
  ! Sequential QUMOND seeding uses a separate post-feedback pass.
  ! Romain Teyssier, October 7th, 2007
  !-------------------------------------------------------------------------------
  ! local constants
  integer::ilevel,ivar,info,icpu,igrid,npartbound,isink,nelvelmax_loc
  integer::tree_mode,tree_min,tree_max,tree_status
  integer::sink_count_before_merge,capture_groups
  logical::tree_append_experiment,sample_bondi
  character(len=32)::tree_env
  real(dp)::dx_min,vol_min,dx,dx_temp
  integer::nx_loc
  real(dp)::t_stage,t_kill_tree,t_rho_star,t_make_sink,t_kill_cloud
  real(dp)::t_update_pos,t_merge_sink,t_create_cloud,t_tree_rebuild
  real(dp)::t_hydro_sync,t_final_bondi

  ! A capture-only pass must not rebuild clouds for separated bodies.
  ! Use the same FoF implementation as the commit, before touching any tree.
  if(qh_capture_window)then
     call rar_merge_sink_groups(1,.true.,capture_groups)
     if(myid==1)write(*,*) 'RAR_QUMOND_CAPTURE_GROUPS_V1',nstep_coarse,nsink,capture_groups
     if(capture_groups==nsink)return
  endif

  t_kill_tree=0d0
  t_rho_star=0d0
  t_make_sink=0d0
  t_kill_cloud=0d0
  t_update_pos=0d0
  t_merge_sink=0d0
  t_create_cloud=0d0
  t_tree_rebuild=0d0
  t_hydro_sync=0d0
  t_final_bondi=0d0

  ! Opt-in setting and physics eligibility must both be rank uniform. Do not
  ! guard the collectives on local flags: mismatched flags would deadlock.
  tree_env=''
  call get_environment_variable('RAR_SINK_TREE_APPEND_REBUILD',tree_env,status=tree_status)
  tree_mode=0
  if(tree_status==0.and.len_trim(tree_env)>0)then
     if(trim(tree_env)=='1')then
        tree_mode=1
     else if(trim(tree_env)/='0')then
        tree_mode=-1
     endif
  else if(tree_status<0)then
     tree_mode=-1
  endif
  ! Encode eligibility alongside the requested value, retaining -1 as error.
  if(tree_mode>=0.and..not.use_mond.and..not.qh_sink_sources)tree_mode=tree_mode+2
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(tree_mode,tree_min,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(tree_mode,tree_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
#else
  tree_min=tree_mode
  tree_max=tree_mode
#endif
  if(tree_min<0.or.tree_min/=tree_max)then
     if(myid==1)write(*,*) 'ERROR: inconsistent RAR_SINK_TREE_APPEND_REBUILD or physics eligibility'
#ifndef WITHOUTMPI
     call MPI_ABORT(MPI_COMM_WORLD,2,info)
#endif
     error stop 2
  endif
  tree_append_experiment=tree_mode==3
  if(myid==1)then
     write(*,*) 'RAR_SINK_TREE_APPEND_MODE_V1 requested=',mod(tree_mode,2), &
          ' eligible=',tree_mode/2,' enabled=',tree_append_experiment
     if(tree_append_experiment)write(*,*) 'RAR_SINK_TREE_APPEND_REBUILD_V1'
     if(tree_mode==1)write(*,*) 'RAR_SINK_TREE_APPEND_REBUILD ignored for QUMOND sink path'
  endif

  if(verbose)write(*,*)' Entering create_sink'
  ! After a completed coarse step merge_tree_fine has gathered the
  ! live lists to levelmin. Include reception grids before exchange.
  if(tree_append_experiment.and.nstep_coarse>0)then
     call get_environment_variable('RAR_BASE_TREE_AUDIT',tree_env,status=tree_status)
     if(tree_status==0.and.trim(tree_env)=='1')call rar_sink_tree_audit('base')
  endif
  ! Remove particles to finer levels
  t_stage=omp_get_wtime()
  do ilevel=levelmin,nlevelmax
     if(qh_mpi.and.qh_sink_sources)call virtual_tree_fine(ilevel)
     call kill_tree_fine(ilevel)
     if(.not.(qh_mpi.and.qh_sink_sources))call virtual_tree_fine(ilevel)
  end do
  t_kill_tree=t_kill_tree+omp_get_wtime()-t_stage

  call diag_check_nan('sink_post_killtree')

  ! Star density and formation-site scans are needed only when new sinks
  ! may be created. Existing sinks still pass through merge/cloud and
  ! Bondi maintenance when create_sinks is false.
  t_stage=omp_get_wtime()
  if(create_sinks.and.(.not.qh_fresh_sink.or.qh_seed_window))then
     do ilevel=levelmin,nlevelmax
        call kjhan_get_rho_star(ilevel)
     enddo
  endif
  t_rho_star=t_rho_star+omp_get_wtime()-t_stage

  call diag_check_nan('sink_post_rhostar')

  ! Create new sink particles and gather all particles back to level 1.
  t_stage=omp_get_wtime()
  if(create_sinks.and.(.not.qh_fresh_sink.or.qh_seed_window))call kjhan_make_sink(nlevelmax)
  do ilevel=nlevelmax-1,1,-1
     if(create_sinks.and.ilevel>=levelmin.and.(.not.qh_fresh_sink.or.(qh_seed_window.and.nsink==qh_seed_start))) &
          call kjhan_make_sink(ilevel)
     call merge_tree_fine(ilevel)
  end do
  t_make_sink=t_make_sink+omp_get_wtime()-t_stage

  call diag_check_nan('sink_post_makesink')

  ! Remove particle clouds around old sinks
  t_stage=omp_get_wtime()
  call kjhan_kill_cloud(1)
  t_kill_cloud=t_kill_cloud+omp_get_wtime()-t_stage

  ! update sink position before merging sinks and creating clouds
  t_stage=omp_get_wtime()
  ! Native KDK owns physical body coordinates; cloud sampling is not another motion law.
  if(.not.qh_sink_sources)call kjhan_update_sink_position_velocity
  t_update_pos=t_update_pos+omp_get_wtime()-t_stage

  ! Composite capture has its own pass after the completed interval's sources.
  t_stage=omp_get_wtime()
  sink_count_before_merge=nsink
  call merge_sink(1)
  if(qh_capture_window)then
     if(nsink/=capture_groups)then
        if(myid==1)write(*,*) 'ERROR: QUMOND capture group count changed during cloud rebuild'
        call clean_stop
     endif
  endif
  t_merge_sink=t_merge_sink+omp_get_wtime()-t_stage

  ! Create new particle clouds
  t_stage=omp_get_wtime()
  call kjhan_create_cloud(1)
  call kjhan_sync_sink_particle_coordinates
  t_create_cloud=t_create_cloud+omp_get_wtime()-t_stage

  call rar_sink_cloud_census('before_rebuild')
  call rar_sink_tree_audit('before')

  ! Scatter particle to the grid
  t_stage=omp_get_wtime()
  do ilevel=1,nlevelmax
     call make_tree_fine(ilevel)
     if(tree_append_experiment.and.ilevel<levelmin)then
        ! Descend locally owned particles before exchange, then descend any
        ! received parent particles without clearing existing child lists.
        call kill_tree_fine(ilevel)
        call virtual_tree_fine(ilevel)
        call kill_tree_fine_append(ilevel)
     else
        ! Receiving after an unmodified descent can strand incoming clouds
        ! on coarse levels, so receive first on the established path.
        call virtual_tree_fine(ilevel)
        call kill_tree_fine(ilevel)
     endif
  end do
  t_tree_rebuild=t_tree_rebuild+omp_get_wtime()-t_stage
  call rar_sink_cloud_census('after_rebuild')
  call rar_sink_tree_audit('after')

  ! Tree migration changes local particle slots. The pre-migration map used
  ! for coordinate synchronization cannot be used for Bondi sampling.
  if(bondi)call kjhan_refresh_canonical_sink_map

  call diag_check_nan('sink_pre_virt')

  ! Update hydro quantities for split cells
  if(hydro)then
     t_stage=omp_get_wtime()
     do ilevel=nlevelmax,levelmin,-1
        call upload_fine(ilevel)
#ifdef SOLVERmhd
        do ivar=1,nvar+3
#else
        do ivar=1,nvar
#endif
           call make_virtual_fine_dp(uold(1,ivar),ilevel)
        end do
        ! Update boundaries
        if(simple_boundary)call make_boundary_hydro(ilevel)
     end do
     t_hydro_sync=t_hydro_sync+omp_get_wtime()-t_stage
  end if

  call diag_check_nan('sink_post_virt')

  sample_bondi=.not.(qh_sequential_seed.and.qh_seed_window).and. &
       (.not.qh_capture_window.or.nsink<sink_count_before_merge)
  if(sample_bondi)jsink=0d0
  ! Compute Bondi parameters and gather particle
  t_stage=omp_get_wtime()
  do ilevel=nlevelmax,levelmin,-1
     if(bondi.and.sample_bondi)call bondi_hoyle(ilevel)
     call merge_tree_fine(ilevel)
  end do
  if(qh_mpi.and.qh_sink_sources)call virtual_tree_fine(levelmin)
  t_final_bondi=t_final_bondi+omp_get_wtime()-t_stage

  call diag_check_nan('sink_post_bondi')

  if(myid==1)then
     write(*,'(A)') ' === create_sink internal timings ==='
     write(*,'(A,F10.3,A)') '   kill_tree    : ',t_kill_tree,' s'
     write(*,'(A,F10.3,A)') '   rho_star     : ',t_rho_star,' s'
     write(*,'(A,F10.3,A)') '   make_sink    : ',t_make_sink,' s'
     write(*,'(A,F10.3,A)') '   kill_cloud   : ',t_kill_cloud,' s'
     write(*,'(A,F10.3,A)') '   update_pos   : ',t_update_pos,' s'
     write(*,'(A,F10.3,A)') '   merge_sink   : ',t_merge_sink,' s'
     write(*,'(A,F10.3,A)') '   create_cloud : ',t_create_cloud,' s'
     write(*,'(A,F10.3,A)') '   tree_rebuild : ',t_tree_rebuild,' s'
     write(*,'(A,F10.3,A)') '   hydro_sync   : ',t_hydro_sync,' s'
     write(*,'(A,F10.3,A)') '   final_bondi  : ',t_final_bondi,' s'
  endif

end subroutine create_sink
!################################################################
!################################################################
!################################################################
!################################################################
subroutine kjhan_sync_sink_particle_coordinates
  use amr_commons
  use pm_commons
  implicit none
  integer::isink,ipart,idim

  ! kjhan_update_sink_position_velocity updates the cloud-averaged sink
  ! center.  Synchronize only the canonical PTYPE_SINK particle before the
  ! particle tree is rebuilt, so Bondi sampling uses the same physical center.
  ! create_sink has gathered particles to level 1. Fine-level list headers
  ! are not a valid all-level traversal until the tree is rebuilt below this
  ! call. Use the local canonical map freshly populated by kjhan_create_cloud
  ! instead; zero entries belong to another rank and are not local particles.
  if(nsink==0)return
  if(.not.allocated(canonical_sink_part))return
  if(size(canonical_sink_part)<nsink)then
     write(*,*) 'ERROR: incomplete canonical sink map during coordinate sync'
     call clean_stop
  endif
  do isink=1,nsink
     ipart=canonical_sink_part(isink)
     if(ipart==0)cycle
     if(ipart<1.or.ipart>size(idp))then
        write(*,*) 'ERROR: invalid canonical sink particle during coordinate sync',isink,ipart
        call clean_stop
     endif
     if(ptypep(ipart)/=PTYPE_SINK.or.idp(ipart)/=-int(isink,i8b))then
        write(*,*) 'ERROR: canonical sink identity mismatch during coordinate sync',isink,ipart
        call clean_stop
     endif
     do idim=1,ndim
        xp(ipart,idim)=xsink(isink,idim)
        vp(ipart,idim)=vsink(isink,idim)
     enddo
  end do

end subroutine kjhan_sync_sink_particle_coordinates
! Rebuild only from owned particles after tree migration. Coordinates were
! synchronized exactly before migration; no nearest-cloud approximation.
subroutine kjhan_refresh_canonical_sink_map
  use amr_commons
  use pm_commons
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel,igrid,i,ipart,isink,info
  integer,allocatable::counts(:),global_counts(:)
  if(nsink==0)return
  if(.not.allocated(canonical_sink_part))allocate(canonical_sink_part(nsinkmax))
  canonical_sink_part=0
  allocate(counts(nsink),global_counts(nsink));counts=0
  do ilevel=levelmin,nlevelmax
     do i=1,active(ilevel)%ngrid
        igrid=active(ilevel)%igrid(i)
        ipart=headp(igrid)
        do while(ipart>0)
           if(ptypep(ipart)==PTYPE_SINK.and.idp(ipart)<0.and.idp(ipart)>=-int(nsink,i8b))then
              isink=int(-idp(ipart))
              if(all(xp(ipart,1:ndim)==xsink(isink,1:ndim)))then
                 counts(isink)=counts(isink)+1
                 canonical_sink_part(isink)=ipart
              endif
           endif
           ipart=nextp(ipart)
        enddo
     enddo
  enddo
  global_counts=counts
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(counts,global_counts,nsink,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#endif
  if(any(global_counts/=1))then
     if(myid==1)write(*,*)'ERROR: Bondi requires one owned central particle per sink after migration',global_counts
     call clean_stop
  endif
  deallocate(counts,global_counts)
end subroutine kjhan_refresh_canonical_sink_map
!################################################################
!################################################################
!################################################################
!################################################################
subroutine kjhan_make_sink(ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH, twopi
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel
  !----------------------------------------------------------------------
  ! Description: This subroutine create sink particle in cells where some
  ! density threshold is crossed. It also removes from the gas the
  ! corresponding particle mass. On exit, all fluid variables in the cell
  ! are modified. This is done only in leaf cells.
  ! Romain Teyssier, October 7th, 2007
  !----------------------------------------------------------------------
  ! local constants
  real(dp),dimension(1:twotondim,1:3)::xc
  integer ::ncache,nnew,mnew,ivar,ngrid,icpu,index_sink,index_sink_tot,icloud
  integer ::igrid,ix,iy,iz,ind,i,j,n,isink,inew,nx_loc
  integer ::ii,jj,kk,ind_cloud,ncloud
  integer ::ntot,ntot_all,info,ilun,ntot_tmp,izero_myid,ninc,ntot_myid
  integer ::npack,npack_int,ip_buf,idim2,winner
  real(dp),allocatable,dimension(:)::sink_sbuf,sink_rbuf
  integer ,allocatable,dimension(:)::sink_ibuf,sink_jbuf
  logical ::ok_free
  character(LEN=80)::filename
  character(LEN=5)::nchar
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,scale_m
  real(dp)::d,x,y,z,u,v,w,e,temp,zg
  real(dp)::velc,uc,vc,wc,l_jeans,d_jeans,d_thres,dd_sink
  real(dp)::birth_epoch,xx,yy,zz,rr,rmax_sink2,x_half,y_half,z_half,x_box,y_box,z_box
  real(dp),dimension(1:3)::xbound,skip_loc
  real(dp)::dx,dx_loc,scale,vol_loc,dx_min,vol_min,dxx,dyy,dzz,dr_sink,rmax_sink,rmax
  real(dp)::bx1,bx2,by1,by2,bz1,bz2,factG,pi,nCOM,d_star,star_ratio

  integer ,target, allocatable::Pind_grid(:,:),Pind_cell(:,:)
  logical ,target, allocatable::Pok(:,:)
  integer ,pointer:: ind_grid(:), ind_cell(:)
  logical ,pointer:: ok(:)
  integer mythread, nthreads,nwork,icount,jcount
  common /omp1_threads/ mythread
!$omp threadprivate(/omp1_threads/)
  integer ioffsetthread
  integer, dimension(:), allocatable:: iokthread

#ifndef _OPENMP
  integer ,dimension(1:nvector)::ind_grid_new,ind_cell_new,ind_part
#else
  integer ,dimension(:), allocatable::ind_grid_new,ind_cell_new,ind_part,ind_ind
  integer ,dimension(:), allocatable::ind_part_cloud,ind_grid_cloud, ok_true
#endif


  common /openmpmk_sink/ ind_grid, ind_cell, ok,  ioffsetthread
!$omp threadprivate(/openmpmk_sink/)

  integer ,dimension(1:ncpu)::ntot_sink_cpu,ntot_sink_all
  real(dp),dimension(:,:),allocatable::x_tmp,x_tmp_all
  real(dp),dimension(:)  ,allocatable::dens_tmp,dens_tmp_all
  integer ,dimension(:)  ,allocatable::flag_tmp,flag_tmp_all,point2flag2


  if(numbtot(1,ilevel)==0) return
  if(.not. hydro)return
  if(ndim.ne.3)return

!$omp parallel shared(nthreads)
  mythread = omp_get_thread_num()
  if(mythread.eq.0) nthreads = omp_get_num_threads()
!$omp end parallel
  allocate(Pind_grid(1:nvector,0:nthreads-1), Pind_cell(1:nvector,0:nthreads-1))
  allocate(Pok(1:nvector,0:nthreads-1))
  allocate(iokthread(0:nthreads-1))
  iokthread = 0
!$omp parallel
  ind_grid => Pind_grid(:, mythread)
  ind_cell => Pind_cell(:, mythread)
  ok => Pok(:, mythread)
!$omp end parallel


  if(verbose)write(*,*)' +Entering make_sink for level ',ilevel

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3d0

  ! Minimum radius to create a new sink from another
  ! (physical kpc -> code units)
  rmax_sink=r_gal*3.08d21/scale_l*aexp

  pi=twopi/2d0
  factG=1d0
  if(cosmo)factG=3d0/8d0/pi*omega_m*aexp

  ! Density threshold for sink particle creation
  dd_sink=n_sink/scale_nH
  d_star=0d0
  if (star)d_star=n_star/scale_nH

  ! Mesh spacing in that level
  dx=0.5D0**ilevel
  xbound(1:3)=(/dble(nx),dble(ny),dble(nz)/)
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale
  dx_min=scale*0.5D0**nlevelmax/aexp
  rmax=4.0D0*dx_min

  x_half=scale*xbound(1)/2.0; y_half=scale*xbound(2)/2.0; z_half=scale*xbound(3)/2.0
  x_box =scale*xbound(1); y_box =scale*xbound(2); z_box =scale*xbound(3)
  rmax_sink2=rmax_sink**2

  ! Birth epoch
  birth_epoch=t

  ! Cells center position relative to grid center position
  do ind=1,twotondim
     iz=(ind-1)/4
     iy=(ind-1-4*iz)/2
     ix=(ind-1-2*iy-4*iz)
     xc(ind,1)=(dble(ix)-0.5D0)*dx
     xc(ind,2)=(dble(iy)-0.5D0)*dx
     xc(ind,3)=(dble(iz)-0.5D0)*dx
  end do

  xx=0.0; yy=0.0;zz=0.0
  ncloud=0
#if NDIM==3
  do kk=-8,8
     zz=dble(kk)*dx_min/2.0
#endif
#if NDIM>1
     do jj=-8,8
   yy=dble(jj)*dx_min/2.0
#endif
   do ii=-8,8
      xx=dble(ii)*dx_min/2.0
      rr=sqrt(xx*xx+yy*yy+zz*zz)
      if(rr<=rmax)ncloud=ncloud+1
   end do
#if NDIM>1
     end do
#endif
#if NDIM==3
  end do
#endif

  ! Set new sink variables to old ones
  msink_new=0d0; xsink_new=0d0; dMsmbh_new=0d0; Esave_new=0d0; vsink_new=0d0; oksink_new=0d0; tsink_new=0d0; idsink_new=0
  bhspin_new=0d0; spinmag_new=0d0

#if NDIM==3

  !------------------------------------------------
  ! Convert hydro variables to primitive variables
  !------------------------------------------------
  ncache=active(ilevel)%ngrid
!$omp parallel do private(igrid,ngrid,ind,i,d,u,v,w,e,bx1,by1,bz1,bx2,by2,bz2)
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
           d=uold(ind_cell(i),1)
           u=uold(ind_cell(i),2)/d
           v=uold(ind_cell(i),3)/d
           w=uold(ind_cell(i),4)/d
           e=uold(ind_cell(i),5)/d
#ifdef SOLVERmhd
           bx1=uold(ind_cell(i),6)
           by1=uold(ind_cell(i),7)
           bz1=uold(ind_cell(i),8)
           bx2=uold(ind_cell(i),nvar+1)
           by2=uold(ind_cell(i),nvar+2)
           bz2=uold(ind_cell(i),nvar+3)
           e=e-0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)/d
#endif
           e=e-0.5d0*(u**2+v**2+w**2)
           uold(ind_cell(i),1)=d
           uold(ind_cell(i),2)=u
           uold(ind_cell(i),3)=v
           uold(ind_cell(i),4)=w
           uold(ind_cell(i),5)=e
           ! No AGN formation site by default
           flag2(ind_cell(i))=1
        end do
        if(metal)then
           do i=1,ngrid
              d=uold(ind_cell(i),1)
              w=uold(ind_cell(i),imetal)/d
              uold(ind_cell(i),imetal)=w
           end do
        endif
     end do
  end do

  !------------------------------
  ! Determine AGN formation sites
  !------------------------------
  call kjhan_quenching(ilevel)

  !----------------------------
  ! Compute number of new sinks
  !----------------------------
  ntot=0
  ! Loop over grids
  ncache=active(ilevel)%ngrid
!$omp parallel do private(igrid,ngrid,i,ind, d, star_ratio, temp, d_jeans, d_thres, x,y,z,isink, dxx, dr_sink, dyy, dzz ) reduction(+: ntot) schedule(static)
  do igrid=1,ncache,nvector
     ngrid=MIN(nvector,ncache-igrid+1)
     do i=1,ngrid
       ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
     end do
     ! Density threshold crossed ---> logical array ok(i)
     do ind=1,twotondim
       do i=1,ngrid
          ind_cell(i)=ICELL_OF(ind_grid(i),ind)
       end do
       ! Flag leaf cells
       do i=1,ngrid
          ok(i)=son(ind_cell(i))==0
       end do
       ! Create new sink if the gas density exceed some threshold
       do i=1,ngrid
          d=uold(ind_cell(i),1)
          star_ratio=rho_star(ind_cell(i))/(d+rho_star(ind_cell(i)))

          ! Jeans length related density threshold
          temp=max(uold(ind_cell(i),5)*(gamma-1.0),smallc**2)
          d_jeans=temp*pi/(4.0d0*dx_loc)**2/factG
          d_thres=d_jeans

          ! User defined density threshold
          !d_thres=dd_sink

           ! Check if the stellar density is higher than a star formation threshold
           if(star.and.rho_star(ind_cell(i))<d_star)ok(i)=.false.
!!$      ! Check if the star ratio is higher than a certain fraction
!!$      if(star.and.star_ratio<star_ratio_floor)ok(i)=.false.
          ! Check if the density is higher than star formation threshold
          if(d      <d_star )ok(i)=.false.
          ! Check if gas is Jeans unstable
          if(d      <d_thres)ok(i)=.false.
          ! Quenching criterion
           if(flag2(ind_cell(i))==1)ok(i)=.false.
           if(rar_birth_level>0)then
              ! Only imetal was divided by density in the conversion above.
              if(.not.rar_birth_allowed(ilevel,uold(ind_cell(i),nvar),d))ok(i)=.false.
           endif

          if(ok(i))then
             x=(xg(ind_grid(i),1)+xc(ind,1)-skip_loc(1))*scale
             y=(xg(ind_grid(i),2)+xc(ind,2)-skip_loc(2))*scale
             z=(xg(ind_grid(i),3)+xc(ind,3)-skip_loc(3))*scale
             do isink=1,nsink
               dxx=x-xsink(isink,1)
               if(dxx> x_half)then
                  dxx=dxx-x_box
               endif
               if(dxx<-x_half)then
                  dxx=dxx+x_box
               endif
               dr_sink=dxx*dxx
               dyy=y-xsink(isink,2)
               if(dyy> y_half)then
                  dyy=dyy-y_box
               endif
               if(dyy<-y_half)then
                  dyy=dyy+y_box
               endif
               dr_sink=dyy*dyy+dr_sink
               dzz=z-xsink(isink,3)
               if(dzz> z_half)then
                  dzz=dzz-z_box
               endif
               if(dzz<-z_half)then
                  dzz=dzz+z_box
               endif
               dr_sink=dzz*dzz+dr_sink
               if(dr_sink .le. rmax_sink2)ok(i)=.false.
             enddo
          endif

       end do
       ! Calculate number of new sinks in each cell plus cloud particles
       do i=1,ngrid
          flag2(ind_cell(i))=0
          if(ok(i))then
             ntot=ntot+1
             iokthread(mythread) = iokthread(mythread) + 1
             flag2(ind_cell(i))=1
          endif
       enddo
     end do
  end do



  if(verbose)write(*,*)'Check multiple sink creation',ntot
  !--------------------------------------------------------------------------------------
  !------NEW: This part avoids multiple sink creation at same coarse time step ----------
  !--------------------------------------------------------------------------------------
  allocate(point2flag2(1:ntot))
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(ntot,ntot_tmp,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#endif
#ifdef WITHOUTMPI
  ntot_tmp=ntot
#endif
  allocate(x_tmp(1:ntot_tmp,1:3),dens_tmp(1:ntot_tmp),flag_tmp(1:ntot_tmp))
  x_tmp=0d0;dens_tmp=0d0;flag_tmp=0
#ifndef WITHOUTMPI
  ntot_sink_cpu=0; ntot_sink_all=0
  ntot_sink_cpu(myid)=ntot
  call MPI_ALLREDUCE(ntot_sink_cpu,ntot_sink_all,ncpu,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
  ntot_sink_cpu(1)=ntot_sink_all(1)
  do icpu=2,ncpu
     ntot_sink_cpu(icpu)=ntot_sink_cpu(icpu-1)+ntot_sink_all(icpu)
  end do
#endif
  if(myid.gt.1)then
     izero_myid=ntot_sink_cpu(myid-1)
  else
     izero_myid=0
  endif
  ninc=0
#ifdef _OPENMP
!$omp parallel
     if(mythread.eq.0) then
     ioffsetthread = 0
     else
     ioffsetthread = sum(iokthread(0:mythread-1))
     endif
!$omp end parallel
#endif
  ! Loop over grids
  ncache=active(ilevel)%ngrid
!$omp parallel do private(igrid,ngrid,i,ind) firstprivate(ninc) schedule(static)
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
   ! Gather cells with a new sink
        do i=1,ngrid
           if (flag2(ind_cell(i))>0)then
              ninc=ninc+1
#ifndef _OPENMP
              x_tmp(izero_myid+ninc,1)=(xg(ind_grid(i),1)+xc(ind,1)-skip_loc(1))*scale
              x_tmp(izero_myid+ninc,2)=(xg(ind_grid(i),2)+xc(ind,2)-skip_loc(2))*scale
              x_tmp(izero_myid+ninc,3)=(xg(ind_grid(i),3)+xc(ind,3)-skip_loc(3))*scale
              dens_tmp(izero_myid+ninc)=uold(ind_cell(i),1)
              flag_tmp(izero_myid+ninc)=1
              point2flag2(ninc)=ind_cell(i)
              ! This is a local pointer that is not shared with other cpus
#else
              nnew=izero_myid+ninc+ioffsetthread
              x_tmp(nnew,1)=(xg(ind_grid(i),1)+xc(ind,1)-skip_loc(1))*scale
              x_tmp(nnew,2)=(xg(ind_grid(i),2)+xc(ind,2)-skip_loc(2))*scale
              x_tmp(nnew,3)=(xg(ind_grid(i),3)+xc(ind,3)-skip_loc(3))*scale
              dens_tmp(nnew)=uold(ind_cell(i),1)
              flag_tmp(nnew)=1
              point2flag2(ninc+ioffsetthread)=ind_cell(i)
              ! This is a local pointer that is not shared with other cpus
#endif
           end if
        end do
     enddo
  enddo
#ifndef WITHOUTMPI
  allocate(x_tmp_all(1:ntot_tmp,1:3),dens_tmp_all(1:ntot_tmp),flag_tmp_all(1:ntot_tmp))
  call MPI_ALLREDUCE(x_tmp   ,x_tmp_all   ,ntot_tmp*3,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(dens_tmp,dens_tmp_all,ntot_tmp  ,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(flag_tmp,flag_tmp_all,ntot_tmp  ,MPI_INTEGER         ,MPI_SUM,MPI_COMM_WORLD,info)
  x_tmp   =x_tmp_all
  dens_tmp=dens_tmp_all
  flag_tmp=flag_tmp_all
  deallocate(x_tmp_all,dens_tmp_all,flag_tmp_all)
#endif
  ! One seed per synchronized epoch, on the finest eligible level.
  ! Compare global owner candidates before the legacy rank-ordered filter.
  if(qh_sequential_seed.and.ntot_tmp>0)then
     winner=1
     do i=1,ntot_tmp
        if(flag_tmp(i)/=1.or..not.(dens_tmp(i)>0d0))call qumond_history_abort()
        if(dens_tmp(i)>dens_tmp(winner))then
           winner=i
        else if(dens_tmp(i)==dens_tmp(winner))then
           do j=1,3
              if(x_tmp(i,j)<x_tmp(winner,j))winner=i
              if(winner==i.or.x_tmp(i,j)>x_tmp(winner,j))exit
           enddo
        endif
     enddo
     flag_tmp=0
     flag_tmp(winner)=1
     if(myid==1)write(*,*) 'RAR_SEQUENTIAL_SITE_V1',nstep_coarse,ilevel,ntot_tmp,x_tmp(winner,:),dens_tmp(winner)
  endif
! Sequential loop: flag_tmp writes must be ordered to avoid race conditions
!!$omp parallel do private(i,x,y,z,j,dxx,dr_sink,dyy,dzz) schedule(dynamic)
  do i=1,ntot_tmp
     if(flag_tmp(i).eq.1)then
        x=x_tmp(i,1);y=x_tmp(i,2);z=x_tmp(i,3)
        do j=i+1,ntot_tmp
           if(flag_tmp(j).eq.1)then
              dxx=x-x_tmp(j,1)
              if(dxx> x_half)then
                 dxx=dxx-x_box
              endif
              if(dxx<-x_half)then
                 dxx=dxx+x_box
              endif
              dr_sink=dxx*dxx
              dyy=y-x_tmp(j,2)
              if(dyy> y_half)then
                 dyy=dyy-y_box
              endif
              if(dyy<-y_half)then
                 dyy=dyy+y_box
              endif
              dr_sink=dyy*dyy+dr_sink
              dzz=z-x_tmp(j,3)
              if(dzz> z_half)then
                 dzz=dzz-z_box
              endif
              if(dzz<-z_half)then
                 dzz=dzz+z_box
              endif
              dr_sink=dzz*dzz+dr_sink
              if(dr_sink .le. rmax_sink2)then
                 ! Keep the largest gas density region
                 if(dens_tmp(i).ge.dens_tmp(j))then
                    flag_tmp(j)=0
                 else
                    flag_tmp(i)=0
                 endif
              endif
           endif
        enddo
     endif
  enddo
  ntot_myid=ntot
  ntot=0
!!$omp parallel do private(i) reduction(+:ntot)
  do i=1,ntot_myid
     if(flag_tmp(izero_myid+i).eq.1)then
        ntot=ntot+1
     else
        flag2(point2flag2(i))=0
     endif
  enddo
  deallocate(x_tmp,dens_tmp,flag_tmp,point2flag2)
  !--------------------------------------------------------------------------------------
  !------NEW: This part avoids multiple sink creation at same coarse time step ----------
  !--------------------------------------------------------------------------------------
  if(verbose)write(*,*)'multiple sink creation checked',ntot

  !---------------------------------
  ! Check for free particle memory
  !---------------------------------
  ok_free=(numbp_free-ntot*ncloud)>=0
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(numbp_free,numbp_free_tot,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,info)
#endif
#ifdef WITHOUTMPI
  numbp_free_tot=numbp_free
#endif
  if(.not. ok_free)then
     if(cosmo.and.pic.and.npartmax_auto)then
        ! All OpenMP discovery loops have completed; grow before creation.
        call grow_particle_bundle(npartmax-numbp_free+ntot*ncloud)
     else
        write(*,*)'No more free memory for particles'
        write(*,*)ncloud,ntot
        write(*,*)'Increase npartmax'
#ifndef WITHOUTMPI
        call MPI_ABORT(MPI_COMM_WORLD,1,info)
#else
        stop
#endif
     endif
  end if

  !---------------------------------
  ! Compute global sink statistics
  !---------------------------------
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(ntot,ntot_all,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#endif
#ifdef WITHOUTMPI
  ntot_all=ntot
#endif
#ifndef WITHOUTMPI
  ntot_sink_cpu=0; ntot_sink_all=0
  ntot_sink_cpu(myid)=ntot
  call MPI_ALLREDUCE(ntot_sink_cpu,ntot_sink_all,ncpu,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
  ntot_sink_cpu(1)=ntot_sink_all(1)
  do icpu=2,ncpu
     ntot_sink_cpu(icpu)=ntot_sink_cpu(icpu-1)+ntot_sink_all(icpu)
  end do
#endif

  if(qh_sequential_seed)then
     if(.not.qh_seed_window.or.nsink/=qh_seed_start.or.ntot_all/=min(1,ntot_tmp).or. &
          nsink+ntot_all>nsinkmax.or.nindsink>huge(nindsink)-ntot_all)then
        write(*,*) 'Invalid sequential sink count or capacity',nsink,ntot_all,nsinkmax
        call qumond_history_abort()
     endif
  else if(qh_fresh_sink.and.(.not.qh_seed_window.or.nsink+ntot_all>1))then
     write(*,*) 'Fresh composite mode admits only one sink at a synchronized endpoint'
     call clean_stop
  endif
  nsink=nsink+ntot_all
  nindsink=nindsink+ntot_all
  if(nsink>nsinkmax)then
     write(*,'(" Increase nsinkmax ",I7,I7)'),nsink,nsinkmax
#ifndef WITHOUTMPI
    call MPI_ABORT(MPI_COMM_WORLD,1,info)
#else
    stop
#endif
 endif
  if(myid==1)then
     if(ntot_all.gt.0)then
   write(*,'(" Level = ",I6," New sink = ",I6," Tot =",I8)')ilevel,ntot_all,nsink
     endif
  end if



  !------------------------------
  ! Create new sink particles
  !------------------------------
  ! Starting identity number
  if(myid==1)then
     index_sink=nsink-ntot_all
     index_sink_tot=nindsink-ntot_all
  else
     index_sink=nsink-ntot_all+ntot_sink_cpu(myid-1)
     index_sink_tot=nindsink-ntot_all+ntot_sink_cpu(myid-1)
  end if

! print *, myid, nsink, ntot_all, index_sink, index_sink_tot

  ! Loop over grids
  ncache=active(ilevel)%ngrid
#ifndef _OPENMP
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

   ! Gather cells with a new sink
       nnew=0
       do i=1,ngrid
          if (flag2(ind_cell(i))>0)then
             nnew=nnew+1
             ind_grid_new(nnew)=ind_grid(i)
             ind_cell_new(nnew)=ind_cell(i)
          end if
       end do

   ! Create new sink particles
       do i=1,nnew
          index_sink=index_sink+1
          index_sink_tot=index_sink_tot+1

          ! Get gas variables
          d=uold(ind_cell_new(i),1)
          u=uold(ind_cell_new(i),2)
          v=uold(ind_cell_new(i),3)
          w=uold(ind_cell_new(i),4)
          e=uold(ind_cell_new(i),5)

          ! Get gas cell position
          x=(xg(ind_grid_new(i),1)+xc(ind,1)-skip_loc(1))*scale
          y=(xg(ind_grid_new(i),2)+xc(ind,2)-skip_loc(2))*scale
          z=(xg(ind_grid_new(i),3)+xc(ind,3)-skip_loc(3))*scale

          ! Mass of the new sink

          ! Jeans length related density threshold
          temp=max(e*(gamma-1.0),smallc**2)
          d_jeans=temp*pi/(4.0d0*dx_loc)**2/factG
          d_thres=d_jeans
          !d_thres=0.25d0*d

          ! User defined density threshold
          !d_thres=dd_sink

          msink_new (index_sink)=min((d-d_thres/4.0)*dx_loc**3,Mseed*2d33/scale_m)
          dMsmbh_new(index_sink)=0d0
          Esave_new (index_sink)=0d0
          oksink_new(index_sink)=1d0
          bhspin_new(index_sink,1:ndim)=0d0
          spinmag_new(index_sink)=0d0

          ! Update linked list
          ind_grid_cloud(1)=ind_grid_new(i)
          call remove_free(ind_part_cloud,1)
          call add_list(ind_part_cloud,ind_grid_cloud,ok_true,1)
          ind_cloud=ind_part_cloud(1)

          ! Set new sink particle variables
          tp(ind_cloud)=0d0       ! Birth epoch
          ptypep(ind_cloud)=PTYPE_SINK  ! Mark as sink cloud particle
          mp(ind_cloud)=msink_new(index_sink) ! Mass
          levelp(ind_cloud)=ilevel    ! Level
          idp(ind_cloud)=-index_sink    ! Identity
          xp(ind_cloud,1)=x
          xp(ind_cloud,2)=y
          xp(ind_cloud,3)=z
          vp(ind_cloud,1)=u
          vp(ind_cloud,2)=v
          vp(ind_cloud,3)=w
          idsink_new(index_sink) =index_sink_tot
          tsink_new(index_sink)  =birth_epoch
          xsink_new(index_sink,1)=x
          xsink_new(index_sink,2)=y
          xsink_new(index_sink,3)=z
          vsink_new(index_sink,1)=u
          vsink_new(index_sink,2)=v
          vsink_new(index_sink,3)=w

          uold(ind_cell_new(i),1)=d-msink_new(index_sink)/dx_loc**3
          if(rar_birth_level>0.or.qh_fresh_sink)call rar_seed_densities(uold(ind_cell_new(i),ichem:nvar), &
               d,uold(ind_cell_new(i),1))

       end do
       ! End loop over new sink particle cells

     end do
     ! End loop over cells
  end do
#else
  iokthread=0
  nnew = 0
!$omp parallel do private(igrid,ngrid,ind,i) reduction(+:nnew) schedule(static)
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

   ! Gather cells with a new sink
       do i=1,ngrid
          if (flag2(ind_cell(i))>0)then
             nnew=nnew+1
             iokthread(mythread) = iokthread(mythread) + 1
          end if
       end do
     enddo
  enddo
  mnew = nnew
  if(nnew .ge.1) then
     allocate(ind_grid_new(1:nnew), ind_cell_new(1:nnew), ind_part_cloud(1:nnew))
     allocate(ind_grid_cloud(1:nnew))
     allocate(ok_true(1:nnew))
     allocate(ind_ind(1:nnew))
  endif

#ifdef _OPENMP
!$omp parallel
  if(mythread.eq.0) then
    ioffsetthread = 0
  else
    ioffsetthread = sum(iokthread(0:mythread-1))
  endif
!$omp end parallel
#endif

  nnew = 0
  if(mnew .ge. 1) then
!$omp parallel do private(igrid,ngrid,ind,i) firstprivate(nnew) schedule(static)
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

      ! Gather cells with a new sink
          do i=1,ngrid
             if (flag2(ind_cell(i))>0)then
                nnew=nnew+1
                ind_grid_new(nnew+ioffsetthread)=ind_grid(i)
                ind_grid_cloud(nnew+ioffsetthread)=ind_grid(i)
                ind_cell_new(nnew+ioffsetthread)=ind_cell(i)
                ind_ind     (nnew+ioffsetthread)=ind
             end if
          end do
        enddo
     enddo
  endif
! call mpi_barrier(MPI_COMM_WORLD, info) if(verbose) print *,'### 1'
  if(mnew .ge. 1) then
     ok_true = .true.
     call remove_free(ind_part_cloud,mnew)
     call add_list(ind_part_cloud, ind_grid_cloud, ok_true, mnew)
  endif
! call mpi_barrier(MPI_COMM_WORLD, info) if(verbose) print *,'### 2'



  if(mnew .ge.1) then

!$omp parallel private(igrid,ngrid,ind,i, nnew,d,u,v,w,e,x,y,z,&
!$omp                  temp,d_jeans,d_thres, ind_cloud) &
!$omp          firstprivate(index_sink,index_sink_tot)
      nnew = iokthread(mythread)
      index_sink = index_sink + ioffsetthread     ! Thread shift
      index_sink_tot = index_sink_tot + ioffsetthread     ! Thread shift
   ! Create new sink particles
       do i=ioffsetthread + 1 ,ioffsetthread + nnew
          index_sink=index_sink+1
          index_sink_tot=index_sink_tot+1

          ind = ind_ind(i)

          ! Get gas variables
          d=uold(ind_cell_new(i),1)
          u=uold(ind_cell_new(i),2)
          v=uold(ind_cell_new(i),3)
          w=uold(ind_cell_new(i),4)
          e=uold(ind_cell_new(i),5)

          ! Get gas cell position
          x=(xg(ind_grid_new(i),1)+xc(ind,1)-skip_loc(1))*scale
          y=(xg(ind_grid_new(i),2)+xc(ind,2)-skip_loc(2))*scale
          z=(xg(ind_grid_new(i),3)+xc(ind,3)-skip_loc(3))*scale

          ! Mass of the new sink

          ! Jeans length related density threshold
          temp=max(e*(gamma-1.0),smallc**2)
          d_jeans=temp*pi/(4.0d0*dx_loc)**2/factG
          d_thres=d_jeans
          !d_thres=0.25d0*d

          ! User defined density threshold
          !d_thres=dd_sink

          msink_new (index_sink)=min((d-d_thres/4.0)*dx_loc**3,Mseed*2d33/scale_m)
          dMsmbh_new(index_sink)=0d0
          Esave_new (index_sink)=0d0
          oksink_new(index_sink)=1d0
          bhspin_new(index_sink,1:ndim)=0d0
          spinmag_new(index_sink)=0d0

          ind_cloud=ind_part_cloud(i)

          ! Set new sink particle variables
          tp(ind_cloud)=0d0       ! Birth epoch
          ptypep(ind_cloud)=PTYPE_SINK  ! Mark as sink cloud particle
          mp(ind_cloud)=msink_new(index_sink) ! Mass
          levelp(ind_cloud)=ilevel    ! Level
          idp(ind_cloud)=-index_sink    ! Identity
          xp(ind_cloud,1)=x
          xp(ind_cloud,2)=y
          xp(ind_cloud,3)=z
          vp(ind_cloud,1)=u
          vp(ind_cloud,2)=v
          vp(ind_cloud,3)=w
          idsink_new(index_sink) =index_sink_tot
          tsink_new(index_sink)  =birth_epoch
          xsink_new(index_sink,1)=x
          xsink_new(index_sink,2)=y
          xsink_new(index_sink,3)=z
          vsink_new(index_sink,1)=u
          vsink_new(index_sink,2)=v
          vsink_new(index_sink,3)=w

          uold(ind_cell_new(i),1)=d-msink_new(index_sink)/dx_loc**3
          if(rar_birth_level>0.or.qh_fresh_sink)call rar_seed_densities(uold(ind_cell_new(i),ichem:nvar), &
               d,uold(ind_cell_new(i),1))

       end do
!$omp end parallel
       ! End loop over new sink particle cells
     deallocate(ind_grid_new, ind_cell_new, ind_part_cloud)
     deallocate(ind_grid_cloud)
     deallocate(ok_true)
     deallocate(ind_ind)
  endif
#endif
  ! End loop over grids

! call mpi_barrier(MPI_COMM_WORLD, info) if(verbose) print *,'### 3'
  !---------------------------------------------------------
  ! Convert hydro variables back to conservative variables
  !---------------------------------------------------------
  ncache=active(ilevel)%ngrid
!$omp parallel do private(igrid, ngrid, i, ind, d,u,v,w,e,&
!$omp                     bx1,by1,bz1,bx2,by2, bz2) schedule(dynamic)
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
          d=uold(ind_cell(i),1)
          u=uold(ind_cell(i),2)
          v=uold(ind_cell(i),3)
          w=uold(ind_cell(i),4)
          e=uold(ind_cell(i),5)
#ifdef SOLVERmhd
          bx1=uold(ind_cell(i),6)
          by1=uold(ind_cell(i),7)
          bz1=uold(ind_cell(i),8)
          bx2=uold(ind_cell(i),nvar+1)
          by2=uold(ind_cell(i),nvar+2)
          bz2=uold(ind_cell(i),nvar+3)
          e=e+0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)/d
#endif
          e=e+0.5d0*(u**2+v**2+w**2)
          uold(ind_cell(i),1)=d
          uold(ind_cell(i),2)=d*u
          uold(ind_cell(i),3)=d*v
          uold(ind_cell(i),4)=d*w
          uold(ind_cell(i),5)=d*e
       end do
       if(metal)then
          do i=1,ngrid
             d=uold(ind_cell(i),1)
             w=uold(ind_cell(i),imetal)
             uold(ind_cell(i),imetal)=d*w
          end do
       endif
     end do
  end do

#ifndef WITHOUTMPI
  ! Pack 15 real fields: oksink(1)+msink(1)+xsink(3)+vsink(3)+tsink(1)+dMsmbh(1)+Esave(1)+bhspin(3)+spinmag(1)
  npack = 15*nsink
  npack_int = nsink
  allocate(sink_sbuf(1:npack), sink_rbuf(1:npack))
  allocate(sink_ibuf(1:npack_int), sink_jbuf(1:npack_int))
  ip_buf = 0
  sink_sbuf(ip_buf+1:ip_buf+nsink) = oksink_new(1:nsink);  ip_buf = ip_buf + nsink
  sink_sbuf(ip_buf+1:ip_buf+nsink) = msink_new(1:nsink);   ip_buf = ip_buf + nsink
  do idim2=1,ndim
     sink_sbuf(ip_buf+1:ip_buf+nsink) = xsink_new(1:nsink,idim2); ip_buf = ip_buf + nsink
  end do
  do idim2=1,ndim
     sink_sbuf(ip_buf+1:ip_buf+nsink) = vsink_new(1:nsink,idim2); ip_buf = ip_buf + nsink
  end do
  sink_sbuf(ip_buf+1:ip_buf+nsink) = tsink_new(1:nsink);   ip_buf = ip_buf + nsink
  sink_sbuf(ip_buf+1:ip_buf+nsink) = dMsmbh_new(1:nsink);  ip_buf = ip_buf + nsink
  sink_sbuf(ip_buf+1:ip_buf+nsink) = Esave_new(1:nsink);   ip_buf = ip_buf + nsink
  do idim2=1,ndim
     sink_sbuf(ip_buf+1:ip_buf+nsink) = bhspin_new(1:nsink,idim2); ip_buf = ip_buf + nsink
  end do
  sink_sbuf(ip_buf+1:ip_buf+nsink) = spinmag_new(1:nsink); ip_buf = ip_buf + nsink
  sink_ibuf(1:nsink) = idsink_new(1:nsink)
  call MPI_ALLREDUCE(sink_sbuf, sink_rbuf, npack, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
  call MPI_ALLREDUCE(sink_ibuf, sink_jbuf, npack_int, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, info)
  ! Unpack
  ip_buf = 0
  oksink_all=0d0; msink_all=0d0; xsink_all=0d0; vsink_all=0d0
  tsink_all=0d0; dMsmbh_all=0d0; Esave_all=0d0; bhspin_all=0d0; spinmag_all=0d0; idsink_all=0
  oksink_all(1:nsink) = sink_rbuf(ip_buf+1:ip_buf+nsink);  ip_buf = ip_buf + nsink
  msink_all(1:nsink)  = sink_rbuf(ip_buf+1:ip_buf+nsink);  ip_buf = ip_buf + nsink
  do idim2=1,ndim
     xsink_all(1:nsink,idim2) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
  end do
  do idim2=1,ndim
     vsink_all(1:nsink,idim2) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
  end do
  tsink_all(1:nsink)   = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
  dMsmbh_all(1:nsink)  = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
  Esave_all(1:nsink)   = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
  do idim2=1,ndim
     bhspin_all(1:nsink,idim2) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
  end do
  spinmag_all(1:nsink) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
  idsink_all(1:nsink)  = sink_jbuf(1:nsink)
  deallocate(sink_sbuf, sink_rbuf, sink_ibuf, sink_jbuf)
#else
  oksink_all=oksink_new
  msink_all =msink_new
  xsink_all =xsink_new
  vsink_all =vsink_new
  tsink_all =tsink_new
  idsink_all=idsink_new
  dMsmbh_all=dMsmbh_new
  Esave_all =Esave_new
  bhspin_all=bhspin_new
  spinmag_all=spinmag_new
#endif
! call mpi_barrier(MPI_COMM_WORLD, info) if(verbose) print *,'### 4'
!!$omp parallel do private(isink) schedule(dynamic)
  do isink=1,nsink
     if(oksink_all(isink)==1)then
        tsink(isink) =tsink_all(isink)
        idsink(isink)=idsink_all(isink)
        msink(isink) =msink_all(isink)
        dMsmbh(isink)=dMsmbh_all(isink)
        Esave (isink)=Esave_all (isink)
        agn_pending_erg(isink)=0d0 ! Newly created sinks have no accepted radiative fuel.
        agn_mechanical_pending(:,isink)=0d0
        xsink(isink,1:ndim)=xsink_all(isink,1:ndim)
        vsink(isink,1:ndim)=vsink_all(isink,1:ndim)
        bhspin(isink,1:ndim)=bhspin_all(isink,1:ndim)
        spinmag(isink)=spinmag_all(isink)
     endif
  end do

! call mpi_barrier(MPI_COMM_WORLD, info) if(verbose) print *,'### 4'
#endif

#ifdef _OPENMP
  deallocate(Pind_grid,Pind_cell)
  deallocate(Pok)
  deallocate(iokthread)
#endif

end subroutine kjhan_make_sink
!################################################################
!################################################################
!################################################################
!################################################################
subroutine merge_sink(ilevel)
  implicit none
  integer::ilevel,group_count
  call rar_merge_sink_groups(ilevel,.false.,group_count)
end subroutine merge_sink

subroutine rar_merge_sink_groups(ilevel,probe_only,group_count)
  use poisson_commons, only: qh_sink_sources,qumond_history_abort,qh_sequential_seed,qh_seed_window
  use poisson_commons, only: qh_sink_capture,qh_capture_window
  use agn_feedback_deposition, only: agn_merge_pending
  use pm_commons
  use amr_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH, twopi
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel,ilun
  logical,intent(in)::probe_only
  integer,intent(out)::group_count
  integer::capture_min,capture_max
  !------------------------------------------------------------------------
  ! Identify the groups first. Only the committing call may merge sinks.
  ! Each group leaves one sink at its centre of mass.
  !------------------------------------------------------------------------
  real(dp), allocatable :: pending_new(:)
  integer :: pending_error,pending_error_all,pending_channel,channel_error
  real(dp),allocatable::mechanical_merged(:,:)
  integer::j,isink,ii,jj,kk,ind,idim,new_sink
  real(dp)::dx_loc,scale,dx_min,xx,yy,zz,rr,rmax2,rmax
  integer::igrid,jgrid,ipart,jpart,next_part,info
  integer::i,ig,ip,npart1,npart2,icpu,nx_loc
  integer::igrp,jgrp,icomp,gndx,ifirst,ilast,indx
!#ifndef _OPENMP
  integer,dimension(1:nvector),save::ind_grid,ind_part,ind_grid_part
!#else
!  integer,target, allocatable::Pind_grid(:,:),Pind_part(:,:),Pind_grid_part(:,:)
!  integer, pointer:: ind_grid(:), ind_part(:), ind_grid_part(:)
!  common /omp_merge_sink_ind/ ind_grid, ind_part, ind_grid_part
!!$omp threadprivate(/omp_merge_sink_ind/)
!#endif

  integer,dimension(:),allocatable::psink,gsink
  real(dp),dimension(1:3)::xbound,skip_loc
  real(dp)::dx,vol_min

  integer,dimension(:),allocatable::rank_old,idsink_old
  real(dp),dimension(:),allocatable::tsink_old
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(dp)::d0,mstar,nISM,nCOM,vr,cs,factG
  real(dp)::egrav,ekin,uxcom,uycom,uzcom,v2rel1,v2rel2,dx_min2
  real(dp)::q,M1,M2,a1,a2,a1a2,a1L,a2L,Lx,Ly,Lz,Lmod,a1mod,a2mod,mu,Lmodana
  real(dp)::box_extent(3),separation(3),relative_velocity(3),orbital_axis(3)
  real(dp)::ax1,ay1,az1,ax2,ay2,az2
  real(dp)::s4=-0.129d0,s5=-0.384d0,t0=-2.686d0,t2=-3.454d0,t3=+2.353d0,pi
!#ifdef _OPENMP
!  integer, dimension(:), allocatable:: nparticles, ptrhead
!  integer:: nthreads,mythread,npart3
!  common /omp1_threads/ mythread
!!$omp threadprivate(/omp1_threads/)
  integer, external:: Do_FoF_Tree, Do_FoF_Sequential, Omp_Do_FoF_Tree
  integer:: icanon_pos, icanon_grp
  integer, allocatable:: icanon_cnt(:), icanon_off(:), icanon_new(:)
  ! Below this many sinks the sequential O(N^2) search is the fastest of the
  ! three FoF implementations; above it the OMP tree is.  A fixed threshold
  ! rather than a timing probe, so which sinks coalesce cannot depend on how
  ! busy the machine was when the run happened to measure itself.
  integer, parameter:: FOF_OMP_MIN = 300
  integer, dimension(:,:), allocatable:: GroupData
  integer:: ngrp,sisink, fisink,ijsink
!#endif
  interface
     subroutine write_smbh_capture_ledger(ilevel,ngrp,gsink,dx_min,scale,xbound,factG)
       import :: dp
       integer,intent(in)::ilevel,ngrp
       integer,dimension(:),intent(in)::gsink
       real(dp),intent(in)::dx_min,scale,factG
       real(dp),dimension(1:3),intent(in)::xbound
     end subroutine write_smbh_capture_ledger
  end interface
  pi=twopi/2.0d0
  factG=1d0
  if(cosmo)factG=3d0/8d0/pi*omega_m*aexp

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

  group_count=nsink
  if(numbtot(1,ilevel)==0)return
  if(nsink==0)return
  if(verbose)write(*,111)ilevel
!#ifdef _OPENMP
!!$omp parallel
!  mythread = omp_get_thread_num()
!  if(mythread.eq.0) nthreads = omp_get_num_threads()
!!$omp end parallel
!  allocate(nparticles(0:nthreads-1), ptrhead(0:nthreads-1))
!  allocate(Pind_grid(1:nvector,0:nthreads-1), Pind_part(1:nvector,0:nthreads-1))
!  allocate(Pind_grid_part(1:nvector,0:nthreads-1))
!!$omp parallel
!  ind_grid => Pind_grid(:,mythread)
!  ind_part => Pind_part(:,mythread)
!  ind_grid_part => Pind_grid_part(:,mythread)
!!$omp end parallel
!#endif


  ! Mesh spacing in that level
  dx_loc=0.5D0**ilevel
  xbound(1:3)=(/dble(nx),dble(ny),dble(nz)/)
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  box_extent=scale*xbound
  dx_min=scale*0.5D0**nlevelmax/aexp
  dx_min2=dx_min*dx_min
  rmax=4.0D0*dx_min
  rmax2=rmax*rmax

  allocate(psink(1:nsink),gsink(1:nsink))

  allocate(rank_old(1:nsink),idsink_old(1:nsink),tsink_old(1:nsink))

  !-------------------------------
  ! Merge sinks using FOF
  !-------------------------------
!!$omp parallel do private(isink)
  do isink=1,nsink
     psink(isink)=isink
     gsink(isink)=0
  end do

#ifdef NO_OMP
  igrp=0
  icomp=1
  ifirst=2
  do while(icomp.le.nsink)
     gndx=psink(icomp)
     if(gsink(gndx)==0)then
       igrp=igrp+1
       gsink(gndx)=igrp
     endif
     ilast=nsink
     do while((ilast-ifirst+1)>0)
       indx=psink(ifirst)
       xx=xsink(indx,1)-xsink(gndx,1)

       if(xx>scale*xbound(1)/2.0)then
          xx=xx-scale*xbound(1)
       endif
       if(xx<-scale*xbound(1)/2.0)then
          xx=xx+scale*xbound(1)
       endif
       rr=xx**2
#if NDIM>1
       yy=xsink(indx,2)-xsink(gndx,2)
       if(yy>scale*xbound(2)/2.0)then
          yy=yy-scale*xbound(2)
       endif
       if(yy<-scale*xbound(2)/2.0)then
          yy=yy+scale*xbound(2)
       endif
       rr=yy**2+rr
#endif
#if NDIM>2
       zz=xsink(indx,3)-xsink(gndx,3)
       if(zz>scale*xbound(3)/2.0)then
          zz=zz-scale*xbound(3)
       endif
       if(zz<-scale*xbound(3)/2.0)then
          zz=zz+scale*xbound(3)
       endif
       rr=zz**2+rr
#endif
        if(rr.le.rmerge**2.*dx_min2)then
           if(vrel_merge)then
              egrav=msink(indx)*msink(gndx)/(rr+tiny(0.d0))*factG
              uxcom=(msink(indx)*vsink(indx,1)+msink(gndx)*vsink(gndx,1))/(msink(indx)+msink(gndx))
              uycom=(msink(indx)*vsink(indx,2)+msink(gndx)*vsink(gndx,2))/(msink(indx)+msink(gndx))
              uzcom=(msink(indx)*vsink(indx,3)+msink(gndx)*vsink(gndx,3))/(msink(indx)+msink(gndx))
              v2rel1=(vsink(indx,1)-uxcom)**2+(vsink(indx,2)-uycom)**2+(vsink(indx,3)-uzcom)**2
              v2rel2=(vsink(gndx,1)-uxcom)**2+(vsink(gndx,2)-uycom)**2+(vsink(gndx,3)-uzcom)**2
              ekin=0.5d0*(msink(indx)*v2rel1+msink(gndx)*v2rel2)
              if(ekin.lt.egrav)then
                 ifirst=ifirst+1
                 gsink(indx)=igrp
              else
                 psink(ifirst)=psink(ilast)
                 psink(ilast)=indx
                 ilast=ilast-1
              endif
           else
              ifirst=ifirst+1
              gsink(indx)=igrp
           endif
        else
           psink(ifirst)=psink(ilast)
           psink(ilast)=indx
           ilast=ilast-1
        endif
      end do
     icomp=icomp+1
    end do
#else
! if(myid==1) then
     if(nsink < FOF_OMP_MIN)then
        igrp = Do_FoF_Sequential(nsink, psink, gsink, dx_min2, factG)
     else
        igrp = Omp_Do_FoF_Tree(nsink, psink, gsink, dx_min2, factG)
     endif

     ! Canonicalise the grouping, so that nothing downstream depends on which
     ! FoF implementation ran.  Two things vary between them.
     !
     ! The member order: the loop further down walks psink under _OPENMP but
     ! plain sink index otherwise, and gives the group identity to the first
     ! strictly-heavier member, so an exact mass tie is decided by whichever
     ! member is met first.  With every sink seeded at exactly Mseed those ties
     ! are ordinary, and a measured 13 per cent of groups changed which sink
     ! survived purely from that order.
     !
     ! The group number: Do_FoF_Sequential numbers groups in the order its own
     ! tail-swapped psink presents them, while both tree methods number them by
     ! increasing lowest member.  Group numbers become slots in the compacted
     ! sink arrays and then the new sink indices, so a call in which nothing
     ! merges at all can still permute every sink index.
     !
     ! Renumber groups by their lowest member, then emit each group's members in
     ! increasing sink index.  Counting sort, linear in nsink.
     allocate(icanon_cnt(0:igrp), icanon_off(0:igrp), icanon_new(0:igrp))

     icanon_new = 0
     icanon_pos = 0
     do isink = 1, nsink
        icanon_grp = gsink(isink)
        if(icanon_grp >= 1 .and. icanon_grp <= igrp) then
           if(icanon_new(icanon_grp) == 0) then
              icanon_pos = icanon_pos + 1
              icanon_new(icanon_grp) = icanon_pos
           end if
        end if
     end do
     if(icanon_pos /= igrp) then
        if(myid == 1) write(*,*) 'merge_sink: FoF returned ', igrp, &
             & ' groups but only ', icanon_pos, ' are occupied'
        call clean_stop
     end if
     do isink = 1, nsink
        icanon_grp = gsink(isink)
        if(icanon_grp >= 1 .and. icanon_grp <= igrp) &
             & gsink(isink) = icanon_new(icanon_grp)
     end do

     icanon_cnt = 0
     do isink = 1, nsink
        icanon_grp = gsink(isink)
        if(icanon_grp >= 1 .and. icanon_grp <= igrp) &
             & icanon_cnt(icanon_grp) = icanon_cnt(icanon_grp) + 1
     end do
     icanon_pos = 0
     do icanon_grp = 1, igrp
        icanon_off(icanon_grp) = icanon_pos
        icanon_pos = icanon_pos + icanon_cnt(icanon_grp)
     end do
     icanon_pos = 0
     do isink = 1, nsink
        icanon_grp = gsink(isink)
        if(icanon_grp >= 1 .and. icanon_grp <= igrp) then
           icanon_off(icanon_grp) = icanon_off(icanon_grp) + 1
           psink(icanon_off(icanon_grp)) = isink
           icanon_pos = icanon_pos + 1
        end if
     end do
     ! Every sink must land in exactly one group.  A sink with gsink outside
     ! 1..igrp would previously have indexed GroupData out of bounds further
     ! down; here it would instead be dropped from psink and leave a stale
     ! entry behind, which is quieter and worse.  Stop instead.
     if(icanon_pos /= nsink) then
        if(myid == 1) write(*,*) 'merge_sink: ', icanon_pos, ' of ', nsink, &
             & ' sinks carry a group id in 1..', igrp
        call clean_stop
     end if
     deallocate(icanon_cnt, icanon_off, icanon_new)
! endif
! call MPI_Bcast(igrp, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
! call MPI_Bcast(psink, nsink, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
! call MPI_Bcast(gsink, nsink, MPI_INTEGER, 0, MPI_COMM_WORLD, info)
#endif
  group_count=igrp
  if(qh_sink_capture)then
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(group_count,capture_min,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,info)
     if(info/=MPI_SUCCESS)call clean_stop
     call MPI_ALLREDUCE(group_count,capture_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
     if(info/=MPI_SUCCESS)call clean_stop
#else
     capture_min=group_count
     capture_max=group_count
#endif
     if(capture_min/=capture_max.or.capture_min<1.or.capture_max>nsink)then
        if(myid==1)write(*,*) 'ERROR: inconsistent QUMOND capture groups'
        call clean_stop
     endif
  endif
  if(probe_only)return
  new_sink=igrp
  if(qh_capture_window.and.new_sink==nsink)return
  ! Outside the capture pass, preserve the normal singleton update.
  ! Defer any actual reduction in the catalogue until after feedback.
  if(qh_sink_capture.and..not.qh_capture_window.and.new_sink<nsink)return
  if(qh_sink_sources.and..not.qh_capture_window.and.new_sink/=nsink)then
     if(myid==1)write(*,*) 'Composite sink evolution requires an unchanged catalogue at merger search'
     call qumond_history_abort()
  endif
! call mpi_barrier(MPI_COMM_WORLD, info)
  if(myid==1)then
     write(*,*)'Found ',new_sink,' groups from', nsink
     !do isink=1,nsink
     !    write(*,'(3(I4,1x),3(1PE10.3))')isink,psink(isink),gsink(isink),xsink(isink,1:ndim)
     !end do
  endif

  ! Record every member of each group before the irreversible COM
  ! compaction below.  The ledger is diagnostic only: it does not alter
  ! the existing FOF grouping or sink dynamics.
  if(smbh .and. smbh_capture_ledger .and. new_sink < nsink) then
     call write_smbh_capture_ledger(ilevel,new_sink,gsink,dx_min,scale, &
          & xbound,factG)
#ifndef WITHOUTMPI
     ! Rank 1 performs the I/O.  Do not let any rank enter irreversible
     ! compaction until the complete transaction has been flushed and closed.
     call MPI_BARRIER(MPI_COMM_WORLD,info)
#endif
  endif


  !----------------------------------------------------
  ! Compute group centre of mass and average velocity
  !----------------------------------------------------
  allocate(pending_new(new_sink))
  call agn_merge_pending(agn_pending_erg(1:nsink),gsink,pending_new,pending_error)
  allocate(mechanical_merged(4,new_sink))
  do pending_channel=1,4
     call agn_merge_pending(agn_mechanical_pending(pending_channel,1:nsink),gsink, &
          mechanical_merged(pending_channel,:),channel_error)
     pending_error=max(pending_error,channel_error)
  enddo
  if(qh_capture_window)then
     call agn_merge_pending(dMBH_coarse(1:nsink),gsink,dMBH_coarse_new(1:new_sink),channel_error)
     pending_error=max(pending_error,channel_error)
     call agn_merge_pending(dMEd_coarse(1:nsink),gsink,dMEd_coarse_new(1:new_sink),channel_error)
     pending_error=max(pending_error,channel_error)
  endif
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(pending_error,pending_error_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
  pending_error=pending_error_all
#endif
  if(pending_error/=0)then
     if(myid==1)write(*,*) 'Invalid AGN pending energy/merger map before sink compaction'
     call clean_stop
  endif
  xsink_new=0d0; vsink_new=0d0; msink_new=0d0; dMsmbh_new=0d0; Esave_new=0d0; idsink_new=0
  oksink_all=0d0; oksink_new=0d0; tsink_new=0d0
  rank_old=0; idsink_old=0d0; tsink_old=0d0
  bhspin_new=0d0; spinmag_new=0d0

#ifdef _OPENMP
  ngrp = new_sink
  allocate(GroupData(1:ngrp, 1:2))
  do igrp=1,ngrp
     GroupData(igrp,1) = nsink+1
     GroupData(igrp,2) = 0
  enddo
  do ijsink=1,nsink
     igrp = gsink(psink(ijsink))
     GroupData(igrp,1) = MIN(ijsink, GroupData(igrp,1))
     GroupData(igrp,2) = MAX(ijsink, GroupData(igrp,2))
  enddo
!$omp parallel do private(igrp,ijsink,isink,M1,M2,a1,a2,ax1,ay1,az1, &
!$omp ax2,ay2,az2,q,mu,a1mod,a2mod,a1a2,xx,yy,zz,Lx,Ly,Lz,Lmod,a1L,a2L, &
!$omp Lmodana,separation,relative_velocity,orbital_axis)
  do igrp=1, ngrp
  do ijsink = GroupData(igrp, 1), GroupData(igrp,2)
     isink = psink(ijsink)
#else
  do isink=1,nsink
     igrp=gsink(isink)
#endif

     !----------------------------------------------------
     ! This is done to keep track of the most massive sink
     ! after a merger with a companion
     !----------------------------------------------------
     if ( rank_old(igrp) .eq. 0)then
       rank_old(igrp)=isink
       idsink_old(igrp)=idsink(isink)
       tsink_old(igrp) =tsink(isink)
     endif
     if ( msink(isink) .gt. msink(rank_old(igrp)) )then
       rank_old(igrp)=isink
       idsink_new(igrp)=idsink(isink)
       idsink_old(igrp)=idsink(isink)
       tsink_new(igrp) =tsink(isink)
       tsink_old(igrp) =tsink(isink)
     else
       idsink_new(igrp)=idsink_old(igrp)
       tsink_new(igrp) =tsink_old(igrp)
     endif
     !----------------------------------------------------
     !----------------------------------------------------

     !idsink_new(igrp)=idsink(isink)
     if(oksink_new(igrp)==0d0)then
       oksink_all(isink)=igrp
       oksink_new(igrp)=isink
     endif
     !YDspin----------------------------------------------------
     if(msink_new(igrp).ge.msink(isink))then
        if(msink(isink).eq.0d0)then
           write(*,*)'Problem in merge_sink for spins, msink=0'
           stop
        endif
        M1=msink_new(igrp)
        M2=msink(isink)
        a1=ABS(spinmag_new(igrp))
        a2=ABS(spinmag(isink))
        ax1=bhspin_new(igrp,1)
        ay1=bhspin_new(igrp,2)
        az1=bhspin_new(igrp,3)
        ax2=bhspin(isink,1)
        ay2=bhspin(isink,2)
        az2=bhspin(isink,3)
     else
        if(msink_new(igrp).gt.0d0)then
           M1=msink(isink)
           M2=msink_new(igrp)
           a1=ABS(spinmag(isink))
           a2=ABS(spinmag_new(igrp))
           ax1=bhspin(isink,1)
           ay1=bhspin(isink,2)
           az1=bhspin(isink,3)
           ax2=bhspin_new(igrp,1)
           ay2=bhspin_new(igrp,2)
           az2=bhspin_new(igrp,3)
        else
           M2=0d0
        endif
     endif
     if(M2.ne.0d0.and.bhspinmerge)then
        q=M2/M1
        mu=q/(1d0+q)**2
        a1mod=SQRT(ax1**2+ay1**2+az1**2)
        a2mod=SQRT(ax2**2+ay2**2+az2**2)
        if(a1mod>0.and.a2mod>0)then
           a1a2=(ax1*ax2+ay1*ay2+az1*az2)/(a1mod*a2mod)
        else
           a1a2=0d0
        endif
        ! The group position sum is measured from its first member.
        ! Divide both sums by the accumulated mass before taking differences.
        separation=0d0
        separation(1:ndim)=xsink(isink,1:ndim)-xsink(int(oksink_new(igrp)),1:ndim) &
             -xsink_new(igrp,1:ndim)/msink_new(igrp)
        where(separation>0.5d0*box_extent)separation=separation-box_extent
        where(separation<-0.5d0*box_extent)separation=separation+box_extent
        relative_velocity=0d0
        relative_velocity(1:ndim)=vsink(isink,1:ndim)-vsink_new(igrp,1:ndim)/msink_new(igrp)
        ! The spin fit uses only the direction of orbital angular momentum.
        Lx=separation(2)*relative_velocity(3)-separation(3)*relative_velocity(2)
        Ly=separation(3)*relative_velocity(1)-separation(1)*relative_velocity(3)
        Lz=separation(1)*relative_velocity(2)-separation(2)*relative_velocity(1)
        Lmod =SQRT(Lx**2+Ly**2+Lz**2)
        if(a1mod>0.and.a2mod>0.and.Lmod>0.)then
           a1L=(ax1*Lx+ay1*Ly+az1*Lz)/(a1mod*Lmod)
           a2L=(ax2*Lx+ay2*Ly+az2*Lz)/(a2mod*Lmod)
        else
           a1L=0d0
           a2L=0d0
        endif
        Lmodana = s4 / ( 1d0 + q**2 )**2 * ( a1**2 + a2**2*q**4 + 2d0*a1*a2*q**2*a1a2 ) &
             & + ( s5*mu + t0 + 2d0 ) / ( 1d0 + q**2 ) * ( a1*a1L + a2*q**2*a2L ) &
             & + 2d0*SQRT(3d0) + t2*mu + t3*mu**2
        ! A zero relative orbit has no angular momentum direction.
        orbital_axis=0d0
        if(Lmod>0d0)orbital_axis=[Lx,Ly,Lz]/Lmod
        bhspin_new(igrp,1)=1d0/(1d0+q)**2 * ( a1*ax1+a2*ax2*q**2+orbital_axis(1)*Lmodana*q )
        bhspin_new(igrp,2)=1d0/(1d0+q)**2 * ( a1*ay1+a2*ay2*q**2+orbital_axis(2)*Lmodana*q )
        bhspin_new(igrp,3)=1d0/(1d0+q)**2 * ( a1*az1+a2*az2*q**2+orbital_axis(3)*Lmodana*q )
        a1mod=SQRT(sum(bhspin_new(igrp,1:3)**2))
        spinmag_new(igrp)=min(a1mod,maxspin)
        ! Zero spin has no axis to normalize.
        if(a1mod>0d0)bhspin_new(igrp,1:3)=bhspin_new(igrp,1:3)/a1mod
     else
        if ( msink(isink) .gt. msink_new(igrp) )then
           ! Case it's not a merger
           bhspin_new(igrp,1:ndim)=bhspin(isink,1:ndim)
           spinmag_new(igrp)=spinmag(isink)
        endif
     endif
     !YDspin----------------------------------------------------

     msink_new (igrp)=msink_new (igrp)+msink (isink)
     dMsmbh_new(igrp)=dMsmbh_new(igrp)+dMsmbh(isink)
     Esave_new (igrp)=Esave_new (igrp)+Esave (isink)
     xx=xsink(isink,1)-xsink(int(oksink_new(igrp)),1)
     if(xx>scale*xbound(1)*0.5)then
       xx=xx-scale*xbound(1)
     endif
     if(xx<-scale*xbound(1)*0.5)then
       xx=xx+scale*xbound(1)
     endif
     xsink_new(igrp,1)=xsink_new(igrp,1)+msink(isink)*xx
     vsink_new(igrp,1)=vsink_new(igrp,1)+msink(isink)*vsink(isink,1)
#if NDIM>1
     yy=xsink(isink,2)-xsink(int(oksink_new(igrp)),2)
     if(yy>scale*xbound(2)*0.5)then
       yy=yy-scale*xbound(2)
     endif
     if(yy<-scale*xbound(2)*0.5)then
       yy=yy+scale*xbound(2)
     endif
     xsink_new(igrp,2)=xsink_new(igrp,2)+msink(isink)*yy
     vsink_new(igrp,2)=vsink_new(igrp,2)+msink(isink)*vsink(isink,2)
#endif
#if NDIM>2
     zz=xsink(isink,3)-xsink(int(oksink_new(igrp)),3)
     if(zz>scale*xbound(3)*0.5)then
       zz=zz-scale*xbound(3)
     endif
     if(zz<-scale*xbound(3)*0.5)then
       zz=zz+scale*xbound(3)
     endif
     xsink_new(igrp,3)=xsink_new(igrp,3)+msink(isink)*zz
     vsink_new(igrp,3)=vsink_new(igrp,3)+msink(isink)*vsink(isink,3)
#endif
23  end do
#ifdef _OPENMP
  enddo
  deallocate(GroupData)
#endif
! call MPI_BARRIER(MPI_COMM_WORLD, info) if(verbose) print *,'###3'




!!!!$omp parallel do private(isink)
  do isink=1,new_sink
     xsink_new(isink,1)=xsink_new(isink,1)/msink_new(isink)+xsink(int(oksink_new(isink)),1)
     vsink_new(isink,1)=vsink_new(isink,1)/msink_new(isink)
#if NDIM>1
     xsink_new(isink,2)=xsink_new(isink,2)/msink_new(isink)+xsink(int(oksink_new(isink)),2)
     vsink_new(isink,2)=vsink_new(isink,2)/msink_new(isink)
#endif
#if NDIM>2
     xsink_new(isink,3)=xsink_new(isink,3)/msink_new(isink)+xsink(int(oksink_new(isink)),3)
     vsink_new(isink,3)=vsink_new(isink,3)/msink_new(isink)
#endif
  end do
! call MPI_BARRIER(MPI_COMM_WORLD, info) if(verbose) print *,'###4'

  ! Preserve the velocity of any sink that never merged.
  if(qh_capture_window)then
     do isink=1,new_sink
        i=int(oksink_new(isink))
        if(msink_new(isink)==msink(i))vsink_new(isink,:)=vsink(i,:)
     enddo
     dMBH_coarse(1:new_sink)=dMBH_coarse_new(1:new_sink)
     dMEd_coarse(1:new_sink)=dMEd_coarse_new(1:new_sink)
     dMBH_coarse(new_sink+1:nsinkmax)=0d0
     dMEd_coarse(new_sink+1:nsinkmax)=0d0
     eps_sink(1:new_sink)=eps_sink(rank_old(1:new_sink))
  else if(qh_sequential_seed.and.qh_seed_window)then
     do isink=1,nsink
        if(gsink(isink)/=isink.or.idsink_new(isink)/=idsink(isink))call qumond_history_abort()
        vsink_new(isink,:)=vsink(isink,:)
     enddo
  endif
  agn_pending_erg(1:new_sink)=pending_new(1:new_sink)
  agn_pending_erg(new_sink+1:nsinkmax)=0d0
  agn_mechanical_pending(:,1:new_sink)=mechanical_merged
  agn_mechanical_pending(:,new_sink+1:nsinkmax)=0d0
  deallocate(pending_new,mechanical_merged)
  nsink=new_sink
  msink (1:nsink)=msink_new (1:nsink)
  dMsmbh(1:nsink)=dMsmbh_new(1:nsink)
  Esave (1:nsink)=Esave_new (1:nsink)
  idsink(1:nsink)=idsink_new(1:nsink)
  tsink (1:nsink)=tsink_new (1:nsink)
  xsink(1:nsink,1:ndim)=xsink_new(1:nsink,1:ndim)
  vsink(1:nsink,1:ndim)=vsink_new(1:nsink,1:ndim)
  bhspin(1:nsink,1:ndim)=bhspin_new(1:nsink,1:ndim)
  spinmag(1:nsink)=spinmag_new(1:nsink)
  ! Periodic boundary conditions
!$omp parallel do private(isink,xx,yy,zz)
  do isink=1,nsink
     xx=xsink(isink,1)
     if(xx<-scale*skip_loc(1))then
       xx=xx+scale*(xbound(1)-skip_loc(1))
     endif
     if(xx>scale*(xbound(1)-skip_loc(1)))then
       xx=xx-scale*(xbound(1)-skip_loc(1))
     endif
     xsink(isink,1)=xx
#if NDIM>1
     yy=xsink(isink,2)
     if(yy<-scale*skip_loc(2))then
       yy=yy+scale*(xbound(2)-skip_loc(2))
     endif
     if(yy>scale*(xbound(2)-skip_loc(2)))then
       yy=yy-scale*(xbound(2)-skip_loc(2))
     endif
     xsink(isink,2)=yy
#endif
#if NDIM>2
     zz=xsink(isink,3)
     if(zz<-scale*skip_loc(3))then
       zz=zz+scale*(xbound(3)-skip_loc(3))
     endif
     if(zz>scale*(xbound(3)-skip_loc(3)))then
       zz=zz-scale*(xbound(3)-skip_loc(3))
     endif
     xsink(isink,3)=zz
#endif
  enddo

! call MPI_BARRIER(MPI_COMM_WORLD, info) if(verbose) print *,'###5'

  deallocate(psink,gsink)

  deallocate(rank_old,idsink_old,tsink_old)

! call MPI_BARRIER(MPI_COMM_WORLD, info) if(verbose) print *,'###6'
  !-----------------------------------------------------
  ! Remove sink particles that are part of a FOF group.
  !-----------------------------------------------------
  ! Loop over cpus
  do icpu=1,ncpu
     if(numbl(icpu,ilevel).le.0) goto 102
     igrid=headl(icpu,ilevel)
     ig=0
     ip=0
     do jgrid=1,numbl(icpu,ilevel)
        npart1=numbp(igrid)  ! Number of particles in the grid
        npart2=0

        ! Count sink particles
        if(npart1>0)then
           ipart=headp(igrid)
           ! Loop over particles
           do jpart=1,npart1
              ! Save next particle   <--- Very important !!!
              next_part=nextp(ipart)
              if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
                 npart2=npart2+1
              endif
              ipart=next_part  ! Go to next particle
           end do
        endif

        ! Gather sink particles
        if(npart2>0)then
           ig=ig+1
           ind_grid(ig)=igrid
           ipart=headp(igrid)
           ! Loop over particles
           do jpart=1,npart1
              ! Save next particle   <--- Very important !!!
              next_part=nextp(ipart)
              ! Select only sink particles
              if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
                 if(ig==0)then
                    ig=1
                    ind_grid(ig)=igrid
                 end if
                 ip=ip+1
                 ind_part(ip)=ipart
                 ind_grid_part(ip)=ig
              endif
              if(ip==nvector)then
                 call kjhan_kill_sink(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
                 ip=0
                 ig=0
              end if
              ipart=next_part  ! Go to next particle
           end do
           ! End loop over particles
        end if
        igrid=next(igrid)   ! Go to next grid
  end do
     ! End loop over grids
     if(ip>0) call kjhan_kill_sink(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
102  end do
  ! End loop over cpus

111 format('  +Entering merge_sink for level ',I2)

end subroutine rar_merge_sink_groups
!################################################################
!################################################################
!################################################################
!################################################################
subroutine write_smbh_capture_ledger(ilevel,ngrp,gsink,dx_min,scale,xbound,factG)
  use pm_commons
  use amr_commons
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: error_unit
  implicit none

  integer,intent(in)::ilevel,ngrp
  integer,dimension(:),intent(in)::gsink
  real(dp),intent(in)::dx_min,scale,factG
  real(dp),dimension(1:3),intent(in)::xbound

  integer::ledger_unit,ios,igrp,isink,jsink_member,idim
  integer::nmember,member_index,pair_index,anchor,min_id,max_id
  integer::primary_index,primary_sink_id
  integer::expected_pairs
  real(dp)::box_size,total_mass,max_separation
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,scale_m
  real(dp)::redshift
  real(dp),dimension(1:3)::com_pos,com_vel,delta_pos,delta_vel
  real(dp),dimension(1:3)::specific_h,relative_L
  real(dp)::separation2,separation,vrel2,vrel,reduced_mass
  real(dp)::relative_kinetic,potential_1overr,specific_energy
  real(dp)::legacy_binding_proxy
  real(dp)::last_density,last_sound_speed,last_gas_vrel
  logical::pair_finite,within_rmerge,two_body_bound,legacy_pair_bound
  logical::bondi_context_available
  character(len=96)::event_uid
  character(len=8)::classification
  character(len=512)::iomsg

  if(myid /= 1 .or. nsink < 2) return

  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3
  redshift=0d0
  if(aexp > 0d0) redshift=1d0/aexp-1d0

  iomsg=''
  open(newunit=ledger_unit,file=trim(smbh_capture_ledger_file), &
       & status='unknown',position='append',action='write', &
       & form='formatted',iostat=ios,iomsg=iomsg)
  if(ios /= 0) then
     call ledger_io_fatal('open','',ios,iomsg)
  endif

  do igrp=1,ngrp
     nmember=count(gsink(1:nsink) == igrp)
     if(nmember < 2) cycle

     anchor=0
     primary_index=0
     min_id=huge(min_id)
     max_id=-huge(max_id)
     total_mass=0d0
     com_pos=0d0
     com_vel=0d0
     do isink=1,nsink
        if(gsink(isink) /= igrp) cycle
        if(anchor == 0) anchor=isink
        ! This is exactly the survivor rule used by merge_sink below:
        ! strictly larger mass replaces the primary; a mass tie keeps the
        ! first member, and members are traversed in increasing sink index.
        if(primary_index == 0) then
           primary_index=isink
        else if(msink(isink) > msink(primary_index)) then
           primary_index=isink
        endif
        min_id=min(min_id,idsink(isink))
        max_id=max(max_id,idsink(isink))
        total_mass=total_mass+msink(isink)
     enddo

     if(total_mass <= 0d0 .or. anchor == 0 .or. primary_index == 0) then
        write(*,'(A,I0,A,I0)') 'WARNING: invalid SMBH capture group ',igrp, &
             & ' at coarse step ',nstep_coarse
        cycle
     endif
     primary_sink_id=idsink(primary_index)

     do isink=1,nsink
        if(gsink(isink) /= igrp) cycle
        do idim=1,ndim
           delta_pos(idim)=xsink(isink,idim)-xsink(anchor,idim)
           box_size=scale*xbound(idim)
           if(delta_pos(idim) >  0.5d0*box_size) delta_pos(idim)=delta_pos(idim)-box_size
           if(delta_pos(idim) < -0.5d0*box_size) delta_pos(idim)=delta_pos(idim)+box_size
           com_pos(idim)=com_pos(idim)+msink(isink)*delta_pos(idim)
           com_vel(idim)=com_vel(idim)+msink(isink)*vsink(isink,idim)
        enddo
     enddo
     do idim=1,ndim
        box_size=scale*xbound(idim)
        com_pos(idim)=xsink(anchor,idim)+com_pos(idim)/total_mass
        if(com_pos(idim) >= box_size) com_pos(idim)=com_pos(idim)-box_size
        if(com_pos(idim) <  0d0)      com_pos(idim)=com_pos(idim)+box_size
        com_vel(idim)=com_vel(idim)/total_mass
     enddo

     max_separation=0d0
     do isink=1,nsink-1
        if(gsink(isink) /= igrp) cycle
        do jsink_member=isink+1,nsink
           if(gsink(jsink_member) /= igrp) cycle
           delta_pos=0d0
           do idim=1,ndim
              delta_pos(idim)=xsink(jsink_member,idim)-xsink(isink,idim)
              box_size=scale*xbound(idim)
              if(delta_pos(idim) >  0.5d0*box_size) delta_pos(idim)=delta_pos(idim)-box_size
              if(delta_pos(idim) < -0.5d0*box_size) delta_pos(idim)=delta_pos(idim)+box_size
           enddo
           max_separation=max(max_separation,sqrt(sum(delta_pos(1:ndim)**2)))
        enddo
     enddo

     write(event_uid,'(I0,"-",I0,"-",I0,"-",I0,"-",I0)') &
          & nstep_coarse,ilevel,min_id,max_id,nmember
     if(nmember == 2) then
        classification='BINARY'
     else
        classification='MULTIPLE'
     endif
     expected_pairs=nmember*(nmember-1)/2

     iomsg=''
     write(ledger_unit,'(A)',iostat=ios,iomsg=iomsg) &
          & '{"schema_version":1,"record_type":"event_begin","event_uid":"'// &
          & trim(event_uid)//'","classification":"'//trim(classification)// &
          & '","nstep_coarse":'//trim(json_int(nstep_coarse))// &
          & ',"ilevel":'//trim(json_int(ilevel))// &
          & ',"group_index":'//trim(json_int(igrp))// &
          & ',"primary_sink_id":'//trim(json_int(primary_sink_id))// &
          & ',"nmember":'//trim(json_int(nmember))// &
          & ',"expected_pairs":'//trim(json_int(expected_pairs))// &
          & ',"aexp":'//trim(json_real(aexp))// &
          & ',"redshift":'//trim(json_real(redshift))// &
          & ',"t_code":'//trim(json_real(t))// &
          & ',"texp":'//trim(json_real(texp))// &
          & ',"dx_min_code":'//trim(json_real(dx_min))// &
          & ',"rmerge_cells":'//trim(json_real(rmerge))// &
          & ',"merge_radius_code":'//trim(json_real(rmerge*dx_min))// &
          & ',"vrel_merge":'//trim(json_logical(vrel_merge))// &
          & ',"bhspinmerge":'//trim(json_logical(bhspinmerge))// &
          & ',"cosmo":'//trim(json_logical(cosmo))// &
          & ',"ncpu":'//trim(json_int(ncpu))// &
          & ',"levelmin":'//trim(json_int(levelmin))// &
          & ',"nlevelmax":'//trim(json_int(nlevelmax))// &
          & ',"boxlen":'//trim(json_real(boxlen))// &
          & ',"omega_m":'//trim(json_real(omega_m))// &
          & ',"h0":'//trim(json_real(h0))// &
          & ',"factG_code":'//trim(json_real(factG))// &
          & ',"unit_length_cgs":'//trim(json_real(scale_l))// &
          & ',"unit_time_cgs":'//trim(json_real(scale_t))// &
          & ',"unit_density_cgs":'//trim(json_real(scale_d))// &
          & ',"unit_velocity_cgs":'//trim(json_real(scale_v))// &
          & ',"unit_mass_cgs":'//trim(json_real(scale_m))// &
          & ',"total_mass_code":'//trim(json_real(total_mass))// &
          & ',"com_position_code":['//trim(json_real(com_pos(1)))//','// &
          & trim(json_real(com_pos(2)))//','//trim(json_real(com_pos(3)))//']'// &
          & ',"com_velocity_code":['//trim(json_real(com_vel(1)))//','// &
          & trim(json_real(com_vel(2)))//','//trim(json_real(com_vel(3)))//']'// &
          & ',"max_pair_separation_code":'//trim(json_real(max_separation))// &
          & ',"complete":false}'
     if(ios /= 0) call ledger_io_fatal('write event_begin',event_uid,ios,iomsg)

     member_index=0
     do isink=1,nsink
        if(gsink(isink) /= igrp) cycle
        member_index=member_index+1
        bondi_context_available=allocated(d_avgptr) .and. allocated(c_avgptr) .and. allocated(v_avgptr)
        last_density=0d0
        last_sound_speed=0d0
        last_gas_vrel=0d0
        if(bondi_context_available) then
           last_density=d_avgptr(isink)
           last_sound_speed=c_avgptr(isink)
           last_gas_vrel=v_avgptr(isink)
        endif
        iomsg=''
        write(ledger_unit,'(A)',iostat=ios,iomsg=iomsg) &
             & '{"schema_version":1,"record_type":"member","event_uid":"'// &
             & trim(event_uid)//'","member_index":'//trim(json_int(member_index))// &
             & ',"sink_id":'//trim(json_int(idsink(isink)))// &
             & ',"primary_sink_id":'//trim(json_int(primary_sink_id))// &
             & ',"is_primary":'//trim(json_logical(isink == primary_index))// &
             & ',"mass_code":'//trim(json_real(msink(isink)))// &
             & ',"position_code":['//trim(json_real(xsink(isink,1)))//','// &
             & trim(json_real(xsink(isink,2)))//','//trim(json_real(xsink(isink,3)))//']'// &
             & ',"velocity_code":['//trim(json_real(vsink(isink,1)))//','// &
             & trim(json_real(vsink(isink,2)))//','//trim(json_real(vsink(isink,3)))//']'// &
             & ',"formation_time_code":'//trim(json_real(tsink(isink)))// &
             & ',"accreted_mass_code":'//trim(json_real(dMsmbh(isink)))// &
             & ',"bondi_mass_code":'//trim(json_real(dMBH_coarse(isink)))// &
             & ',"eddington_mass_code":'//trim(json_real(dMEd_coarse(isink)))// &
             & ',"saved_feedback_energy_code":'//trim(json_real(Esave(isink)))// &
             & ',"spin_magnitude":'//trim(json_real(spinmag(isink)))// &
             & ',"spin_direction":['//trim(json_real(bhspin(isink,1)))//','// &
             & trim(json_real(bhspin(isink,2)))//','//trim(json_real(bhspin(isink,3)))//']'// &
             & ',"gas_angular_momentum_code":['//trim(json_real(jsink(isink,1)))//','// &
             & trim(json_real(jsink(isink,2)))//','//trim(json_real(jsink(isink,3)))//']'// &
             & ',"last_bondi_context_available":'//trim(json_logical(bondi_context_available))// &
             & ',"last_bondi_density_code":'// &
             & trim(json_optional_real(last_density,bondi_context_available))// &
             & ',"last_bondi_sound_speed_code":'// &
             & trim(json_optional_real(last_sound_speed,bondi_context_available))// &
             & ',"last_bondi_gas_vrel_code":'// &
             & trim(json_optional_real(last_gas_vrel,bondi_context_available))//'}'
        if(ios /= 0) call ledger_io_fatal('write member',event_uid,ios,iomsg)
     enddo

     pair_index=0
     do isink=1,nsink-1
        if(gsink(isink) /= igrp) cycle
        do jsink_member=isink+1,nsink
           if(gsink(jsink_member) /= igrp) cycle
           pair_index=pair_index+1
           delta_pos=0d0
           delta_vel=0d0
           do idim=1,ndim
              delta_pos(idim)=xsink(jsink_member,idim)-xsink(isink,idim)
              box_size=scale*xbound(idim)
              if(delta_pos(idim) >  0.5d0*box_size) delta_pos(idim)=delta_pos(idim)-box_size
              if(delta_pos(idim) < -0.5d0*box_size) delta_pos(idim)=delta_pos(idim)+box_size
              delta_vel(idim)=vsink(jsink_member,idim)-vsink(isink,idim)
           enddo
           separation2=sum(delta_pos(1:ndim)**2)
           separation=sqrt(separation2)
           vrel2=sum(delta_vel(1:ndim)**2)
           vrel=sqrt(vrel2)
           reduced_mass=msink(isink)*msink(jsink_member)/ &
                & (msink(isink)+msink(jsink_member))
           relative_kinetic=0.5d0*reduced_mass*vrel2
           within_rmerge=separation2 <= (rmerge*dx_min)**2
           pair_finite=separation > tiny(0d0) .and. &
                & msink(isink)+msink(jsink_member) > 0d0
           potential_1overr=0d0
           specific_energy=0d0
           legacy_binding_proxy=0d0
           two_body_bound=.false.
           legacy_pair_bound=.false.
           if(pair_finite) then
              potential_1overr=-factG*msink(isink)*msink(jsink_member)/separation
              specific_energy=0.5d0*vrel2-factG* &
                   & (msink(isink)+msink(jsink_member))/separation
              legacy_binding_proxy=factG*msink(isink)*msink(jsink_member)/separation2
              two_body_bound=specific_energy < 0d0
              legacy_pair_bound=relative_kinetic < legacy_binding_proxy
           endif
           specific_h(1)=delta_pos(2)*delta_vel(3)-delta_pos(3)*delta_vel(2)
           specific_h(2)=delta_pos(3)*delta_vel(1)-delta_pos(1)*delta_vel(3)
           specific_h(3)=delta_pos(1)*delta_vel(2)-delta_pos(2)*delta_vel(1)
           relative_L=reduced_mass*specific_h

           iomsg=''
           write(ledger_unit,'(A)',iostat=ios,iomsg=iomsg) &
                & '{"schema_version":1,"record_type":"pair","event_uid":"'// &
                & trim(event_uid)//'","pair_index":'//trim(json_int(pair_index))// &
                & ',"sink_id_1":'//trim(json_int(idsink(isink)))// &
                & ',"sink_id_2":'//trim(json_int(idsink(jsink_member)))// &
                & ',"delta_position_code":['//trim(json_real(delta_pos(1)))//','// &
                & trim(json_real(delta_pos(2)))//','//trim(json_real(delta_pos(3)))//']'// &
                & ',"separation_code":'//trim(json_real(separation))// &
                & ',"delta_velocity_code":['//trim(json_real(delta_vel(1)))//','// &
                & trim(json_real(delta_vel(2)))//','//trim(json_real(delta_vel(3)))//']'// &
                & ',"relative_speed_code":'//trim(json_real(vrel))// &
                & ',"reduced_mass_code":'//trim(json_real(reduced_mass))// &
                & ',"relative_kinetic_code":'//trim(json_real(relative_kinetic))// &
                & ',"newtonian_potential_1overr_code":'// &
                & trim(json_optional_real(potential_1overr,pair_finite))// &
                & ',"two_body_specific_energy_code":'// &
                & trim(json_optional_real(specific_energy,pair_finite))// &
                & ',"specific_angular_momentum_code":['//trim(json_real(specific_h(1)))//','// &
                & trim(json_real(specific_h(2)))//','//trim(json_real(specific_h(3)))//']'// &
                & ',"relative_angular_momentum_code":['//trim(json_real(relative_L(1)))//','// &
                & trim(json_real(relative_L(2)))//','//trim(json_real(relative_L(3)))//']'// &
                & ',"within_rmerge":'//trim(json_logical(within_rmerge))// &
                & ',"two_body_bound":'//trim(json_logical(two_body_bound))// &
                & ',"legacy_binding_proxy_1overr2_code":'// &
                & trim(json_optional_real(legacy_binding_proxy,pair_finite))// &
                & ',"legacy_pair_bound":'//trim(json_logical(legacy_pair_bound))//'}'
           if(ios /= 0) call ledger_io_fatal('write pair',event_uid,ios,iomsg)
        enddo
     enddo

     iomsg=''
     write(ledger_unit,'(A)',iostat=ios,iomsg=iomsg) &
          & '{"schema_version":1,"record_type":"event_end","event_uid":"'// &
          & trim(event_uid)//'","nmember":'//trim(json_int(nmember))// &
          & ',"npair":'//trim(json_int(pair_index))//',"complete":true}'
     if(ios /= 0) call ledger_io_fatal('write event_end',event_uid,ios,iomsg)
     iomsg=''
     flush(ledger_unit,iostat=ios,iomsg=iomsg)
     if(ios /= 0) call ledger_io_fatal('flush transaction',event_uid,ios,iomsg)
  enddo

  iomsg=''
  close(ledger_unit,iostat=ios,iomsg=iomsg)
  if(ios /= 0) call ledger_io_fatal('close','',ios,iomsg)

contains

  subroutine ledger_io_fatal(operation,uid,status,message)
    character(len=*),intent(in)::operation,uid,message
    integer,intent(in)::status
    integer::log_ios

    if(len_trim(uid) > 0) then
       write(error_unit,'(A,1X,A,1X,A,1X,A,I0,1X,A)') &
            & 'FATAL: SMBH capture ledger I/O failure during',trim(operation), &
            & 'event_uid='//trim(uid),'iostat=',status,trim(message)
    else
       write(error_unit,'(A,1X,A,1X,A,1X,A,I0,1X,A)') &
            & 'FATAL: SMBH capture ledger I/O failure during',trim(operation), &
            & 'file='//trim(smbh_capture_ledger_file),'iostat=',status,trim(message)
    endif
    flush(error_unit,iostat=log_ios)
    call clean_stop
  end subroutine ledger_io_fatal

  function json_int(value) result(text)
    integer,intent(in)::value
    character(len=32)::text
    write(text,'(I0)') value
    text=adjustl(text)
  end function json_int

  function json_real(value) result(text)
    real(dp),intent(in)::value
    character(len=32)::text
    if(ieee_is_finite(value)) then
       write(text,'(ES24.16E3)') value
       text=adjustl(text)
    else
       text='null'
    endif
  end function json_real

  function json_optional_real(value,available) result(text)
    real(dp),intent(in)::value
    logical,intent(in)::available
    character(len=32)::text
    if(available) then
       text=json_real(value)
    else
       text='null'
    endif
  end function json_optional_real

  function json_logical(value) result(text)
    logical,intent(in)::value
    character(len=5)::text
    if(value) then
       text='true '
    else
       text='false'
    endif
  end function json_logical

end subroutine write_smbh_capture_ledger
!################################################################
!################################################################
!################################################################
!################################################################
subroutine dump_agn_coarse_state
  use pm_commons
  use amr_commons
  use poisson_commons, only: qh_sink_sources
  use amr_parameters, only: spin_bh,mad_jet,X_floor
  use snrt_agn_efficiency, only: snrt_agn_resolve_efficiency, &
       snrt_agn_efficiency_status_name, snrt_agn_efficiency_mode_name
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: error_unit
  implicit none

  integer::isink,ilun,ios
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,scale_m
  real(dp)::mass_g,mass_msun,bondi_rate,edd_rate,inflow_rate,mdot_msun_yr
  real(dp)::edd_ratio,coarse_edd_ratio,epsilon_r,epsilon_eff,luminosity
  real(dp)::raw_epsilon
  real(dp)::jgas_norm,jbh_norm,cos_angle,angle_rad,angle_deg
  real(dp)::jbh_physical_norm,jbh_physical(1:3)
  real(dp)::alpha_visc,nu_ratio,amod,chieps,mass_8,t_nu1
  real(dp)::rwarp,rsg,msg,dmacc,disk_mass_g,disk_mass_msun
  real(dp)::prefact,redshift
  logical::angle_valid,disk_valid,efficiency_contract_ok
  integer::efficiency_status,efficiency_mode
  integer,save::last_dump_step=-huge(0)
  character(len=8)::feedback_mode
  character(len=256)::efficiency_status_text
  character(len=32)::efficiency_mode_text
  character(len=512)::iomsg
  ! Use the declared Julian year at the ledger boundary.  The disk episode
  ! diagnostic and the source-rate conversion must not disagree by silently
  ! using different year lengths.
  real(dp),parameter::solar_mass_g=1.98847d33
  real(dp),parameter::year_s=3600d0*24d0*365.25d0
  real(dp),parameter::clight_cgs=2.99792458d10
  real(dp),parameter::proton_mass_cgs=1.66d-24
  real(dp),parameter::sigma_thomson_cgs=6.652d-25
  real(dp),parameter::grav_cgs=6.67d-8

  if(.not.agn_coarse_dump .or. myid /= 1 .or. nsink <= 0) return
  ! AGN_feedback is a coarse-step routine.  Preserve its restart guard so a
  ! repeated entry in the same in-memory step cannot emit a duplicate block.
  ! Native sources run after update_time, which has already copied the coarse
  ! index to nstep_coarse_old. They are new endpoint events, not restart replay.
  if(.not.qh_sink_sources.and.nstep_coarse == nstep_coarse_old.and.nstep_coarse > 0)return
  if(nstep_coarse == last_dump_step) return

  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3
  redshift=0d0
  if(aexp > 0d0) redshift=1d0/aexp-1d0
  prefact=4d0*acos(-1d0)*grav_cgs*proton_mass_cgs/ &
       & (sigma_thomson_cgs*clight_cgs)
  alpha_visc=0.1d0
  nu_ratio=4d0*(1d0+7d0*alpha_visc**2)/ &
       & (4d0+alpha_visc**2)/(2d0*alpha_visc**2)

  iomsg=''
  open(newunit=ilun,file=trim(agn_coarse_dump_file),status='unknown', &
       & position='append',action='write',form='formatted',iostat=ios,iomsg=iomsg)
  if(ios /= 0) call agn_dump_io_fatal('open',ios,iomsg)

  do isink=1,nsink
     mass_g=msink(isink)*scale_m
     mass_msun=mass_g/solar_mass_g
     bondi_rate=0d0
     if(ieee_is_finite(dMBHoverdt(isink))) bondi_rate=max(dMBHoverdt(isink),0d0)
     edd_rate=0d0
     if(ieee_is_finite(dMEdoverdt(isink))) edd_rate=max(dMEdoverdt(isink),0d0)
     raw_epsilon=0d0
     if(allocated(eps_sink)) then
        if(size(eps_sink)>=isink) raw_epsilon=eps_sink(isink)
     endif
     call snrt_agn_resolve_efficiency(raw_epsilon,spin_bh,dMBHoverdt(isink), &
          dMEdoverdt(isink),mad_jet,X_floor,epsilon_r,epsilon_eff,inflow_rate, &
          edd_ratio,efficiency_status,efficiency_contract_ok,efficiency_mode)
     efficiency_status_text=snrt_agn_efficiency_status_name(efficiency_status)
     efficiency_mode_text=snrt_agn_efficiency_mode_name(efficiency_mode)
     mdot_msun_yr=inflow_rate*scale_m/scale_t*year_s/solar_mass_g
     coarse_edd_ratio=0d0
     if(ieee_is_finite(dMBH_coarse(isink)) .and. &
          ieee_is_finite(dMEd_coarse(isink)) .and. &
          dMEd_coarse(isink) > tiny(dMEd_coarse(isink))) &
          & coarse_edd_ratio=dMBH_coarse(isink)/dMEd_coarse(isink)
     luminosity=epsilon_eff*inflow_rate*scale_m/scale_t*clight_cgs**2

     jgas_norm=sqrt(sum(jsink(isink,1:ndim)**2))
     jbh_norm=sqrt(sum(bhspin(isink,1:ndim)**2))
     jbh_physical=0d0
     jbh_physical_norm=abs(spinmag(isink))*grav_cgs*mass_g**2/clight_cgs
     if(jbh_norm>tiny(jbh_norm)) &
          & jbh_physical(1:ndim)=bhspin(isink,1:ndim)/jbh_norm*jbh_physical_norm
     angle_valid=jgas_norm>tiny(jgas_norm) .and. jbh_norm>tiny(jbh_norm)
     angle_rad=0d0
     angle_deg=0d0
     if(angle_valid) then
        cos_angle=sum(jsink(isink,1:ndim)*bhspin(isink,1:ndim))/ &
             & (jgas_norm*jbh_norm)
        cos_angle=max(-1d0,min(1d0,cos_angle))
        angle_rad=acos(cos_angle)
        angle_deg=angle_rad*180d0/acos(-1d0)
     endif

     ! Re-evaluate the coherent accretion-episode disk model used by
     ! kjhan_growspin.  This is a diagnostic episode mass, not a persistent
     ! sub-grid disk reservoir.
     amod=abs(spinmag(isink))
     disk_valid=mass_g>0d0 .and. amod>tiny(amod) .and. &
          & edd_ratio>tiny(edd_ratio) .and. epsilon_r>tiny(epsilon_r)
     disk_mass_g=0d0
     disk_mass_msun=0d0
     t_nu1=0d0
     rwarp=0d0
     rsg=0d0
     if(disk_valid) then
        chieps=min(edd_ratio,1d0)/(epsilon_r/0.1d0)
        mass_8=mass_g/(1d8*2d33)
        if(chieps>tiny(chieps) .and. mass_8>tiny(mass_8)) then
           t_nu1=5.3d5*amod**0.875d0*chieps**(-0.75d0)* &
                & nu_ratio**(-0.875d0)*mass_8**1.375d0
           rwarp=6.4d3*amod**0.625d0*mass_8**0.125d0* &
                & chieps**(-0.25d0)*nu_ratio**(-0.625d0)
           dmacc=prefact*mass_g/epsilon_r*min(edd_ratio,1d0)
           if(selfgrav) then
              rsg=5d2*mass_8**(-52d0/45d0)*chieps**(-22d0/45d0)
              if(rsg<rwarp) then
                 msg=6d5*mass_8**(34d0/45d0)*chieps**(4d0/45d0)*2d33
                 disk_mass_g=msg
              else
                 disk_mass_g=dmacc*t_nu1*year_s
              endif
           else
              disk_mass_g=dmacc*t_nu1*year_s
           endif
           disk_valid=ieee_is_finite(disk_mass_g) .and. disk_mass_g>=0d0
           if(disk_valid) disk_mass_msun=disk_mass_g/solar_mass_g
        else
           disk_valid=.false.
        endif
     endif

     feedback_mode='INACTIVE'
     if(dMsmbh(isink)>0d0 .and. dMEd_coarse(isink)>tiny(dMEd_coarse(isink))) then
        feedback_mode='THERMAL'
        if(coarse_edd_ratio<X_floor) feedback_mode='JET'
     endif
     iomsg=''
     write(ilun,'(A)',iostat=ios,iomsg=iomsg) &
          & '{"schema_version":1,"record_type":"agn_coarse_state"'// &
          & ',"ledger_phase":"pre_feedback_pre_reset"'// &
          & ',"source_interval_kind":"instantaneous_pre_reset_state"'// &
          & ',"julian_year_days":365.25'// &
          & ',"nstep_coarse":'//trim(agn_json_int(nstep_coarse))// &
          & ',"sink_id":'//trim(agn_json_int(idsink(isink)))// &
          & ',"aexp":'//trim(agn_json_real(aexp))// &
          & ',"redshift":'//trim(agn_json_real(redshift))// &
          & ',"t_code":'//trim(agn_json_real(t))// &
          & ',"mass_code":'//trim(agn_json_real(msink(isink)))// &
          & ',"mass_msun":'//trim(agn_json_real(mass_msun))// &
          & ',"position_code":['//trim(agn_json_real(xsink(isink,1)))//','// &
          & trim(agn_json_real(xsink(isink,2)))//','//trim(agn_json_real(xsink(isink,3)))//']'// &
          & ',"velocity_code":['//trim(agn_json_real(vsink(isink,1)))//','// &
          & trim(agn_json_real(vsink(isink,2)))//','//trim(agn_json_real(vsink(isink,3)))//']'// &
          & ',"gas_angular_momentum_code":['//trim(agn_json_real(jsink(isink,1)))//','// &
          & trim(agn_json_real(jsink(isink,2)))//','//trim(agn_json_real(jsink(isink,3)))//']'// &
          & ',"gas_angular_momentum_norm_code":'//trim(agn_json_real(jgas_norm))// &
          & ',"bh_spin_direction":['//trim(agn_json_real(bhspin(isink,1)))//','// &
          & trim(agn_json_real(bhspin(isink,2)))//','//trim(agn_json_real(bhspin(isink,3)))//']'// &
          & ',"bh_spin_magnitude":'//trim(agn_json_real(spinmag(isink)))// &
          & ',"bh_angular_momentum_cgs":['//trim(agn_json_real(jbh_physical(1)))//','// &
          & trim(agn_json_real(jbh_physical(2)))//','// &
          & trim(agn_json_real(jbh_physical(3)))//']'// &
          & ',"bh_angular_momentum_norm_cgs":'//trim(agn_json_real(jbh_physical_norm))// &
          & ',"spin_gas_angle_rad":'//trim(agn_json_optional(angle_rad,angle_valid))// &
          & ',"spin_gas_angle_deg":'//trim(agn_json_optional(angle_deg,angle_valid))// &
          & ',"bondi_rate_code":'//trim(agn_json_real(bondi_rate))// &
          & ',"eddington_rate_code":'//trim(agn_json_real(edd_rate))// &
          & ',"inflow_rate_code":'//trim(agn_json_real(inflow_rate))// &
          & ',"inflow_rate_msun_per_yr":'//trim(agn_json_real(mdot_msun_yr))// &
          & ',"eddington_ratio":'//trim(agn_json_real(edd_ratio))// &
          & ',"coarse_bondi_supply_mass_code":'// &
          & trim(agn_json_real(dMBH_coarse(isink)))// &
          & ',"coarse_eddington_limit_mass_code":'// &
          & trim(agn_json_real(dMEd_coarse(isink)))// &
          & ',"coarse_accreted_bh_mass_code":'//trim(agn_json_real(dMsmbh(isink)))// &
          & ',"coarse_eddington_ratio":'//trim(agn_json_real(coarse_edd_ratio))// &
          & ',"raw_radiative_efficiency":'//trim(agn_json_real(raw_epsilon))// &
          & ',"radiative_efficiency":'//trim(agn_json_real(epsilon_r))// &
          & ',"effective_radiative_efficiency":'//trim(agn_json_real(epsilon_eff))// &
          & ',"efficiency_status":'//trim(agn_json_int(efficiency_status))// &
          & ',"efficiency_status_name":"'//trim(efficiency_status_text)//'"'// &
          & ',"efficiency_mode":"'//trim(efficiency_mode_text)//'"'// &
          & ',"efficiency_contract_ok":'//trim(agn_json_logical(efficiency_contract_ok))// &
          & ',"bolometric_luminosity_erg_s":'//trim(agn_json_real(luminosity))// &
          & ',"feedback_mode":"'//trim(feedback_mode)//'"'// &
          & ',"feedback_energy_deferred":'//trim(agn_json_logical(Esave(isink)>0d0))// &
          & ',"disk_model":"coherent_episode"'// &
          & ',"disk_model_valid":'//trim(agn_json_logical(disk_valid))// &
          & ',"disk_episode_mass_g":'//trim(agn_json_optional(disk_mass_g,disk_valid))// &
          & ',"disk_episode_mass_msun":'//trim(agn_json_optional(disk_mass_msun,disk_valid))// &
          & ',"disk_viscous_time_yr":'//trim(agn_json_optional(t_nu1,disk_valid))// &
          & ',"disk_warp_radius_rg":'//trim(agn_json_optional(rwarp,disk_valid))// &
          & ',"disk_self_gravity_radius_rg":'// &
          & trim(agn_json_optional(rsg,disk_valid .and. selfgrav))// &
          & ',"saved_feedback_energy_code":'//trim(agn_json_real(Esave(isink)))// &
          & ',"mean_gas_density_code":'//trim(agn_json_real(d_avgptr(isink)))// &
          & ',"mean_sound_speed_code":'//trim(agn_json_real(c_avgptr(isink)))// &
          & ',"gas_relative_speed_code":'//trim(agn_json_real(v_avgptr(isink)))// &
          & ',"unit_mass_cgs":'//trim(agn_json_real(scale_m))// &
          & ',"unit_time_cgs":'//trim(agn_json_real(scale_t))//'}'
     if(ios /= 0) call agn_dump_io_fatal('write',ios,iomsg)
  enddo

  flush(ilun,iostat=ios,iomsg=iomsg)
  if(ios /= 0) call agn_dump_io_fatal('flush',ios,iomsg)
  close(ilun,iostat=ios,iomsg=iomsg)
  if(ios /= 0) call agn_dump_io_fatal('close',ios,iomsg)
  last_dump_step=nstep_coarse

contains

  function agn_json_int(value) result(text)
    integer,intent(in)::value
    character(len=32)::text
    write(text,'(I0)') value
  end function agn_json_int

  function agn_json_real(value) result(text)
    real(dp),intent(in)::value
    character(len=40)::text
    if(.not.ieee_is_finite(value)) then
       text='null'
    else
       write(text,'(ES24.16E3)') value
       text=adjustl(text)
    endif
  end function agn_json_real

  function agn_json_optional(value,available) result(text)
    real(dp),intent(in)::value
    logical,intent(in)::available
    character(len=40)::text
    if(available .and. ieee_is_finite(value)) then
       write(text,'(ES24.16E3)') value
       text=adjustl(text)
    else
       text='null'
    endif
  end function agn_json_optional

  function agn_json_logical(value) result(text)
    logical,intent(in)::value
    character(len=5)::text
    if(value) then
       text='true'
    else
       text='false'
    endif
  end function agn_json_logical

  subroutine agn_dump_io_fatal(operation,status,message)
    character(len=*),intent(in)::operation,message
    integer,intent(in)::status
    write(error_unit,'(A,1X,A,1X,A,1X,I0,1X,A)') &
         & 'FATAL: AGN coarse-state dump I/O failure during',trim(operation), &
         & trim(agn_coarse_dump_file),status,trim(message)
    call clean_stop
  end subroutine agn_dump_io_fatal

end subroutine dump_agn_coarse_state
!################################################################
!################################################################
!################################################################
!################################################################
subroutine kjhan_kill_sink(ind_grid,ind_part,ind_grid_part,ng,np,ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
  implicit none
  integer::ng,np,ilevel
  integer,dimension(1:nvector)::ind_grid
  integer,dimension(1:nvector)::ind_grid_part,ind_part
  !-----------------------------------------------------------------------
  ! This routine is called by subroutine merge_sink
  ! It removes sink particles that are part of a FOF group.
  !-----------------------------------------------------------------------
  integer::j,isink,ii,jj,kk,ind,idim,isink_new
  integer(i8b):: ksink,ksink_new
  real(dp)::dx_loc,scale,dx_min,xx,yy,zz,rr,rmax
  ! Particle-based arrays
#ifndef _OPENMP
  logical ,dimension(1:nvector),save::ok
#else
  logical ,dimension(1:nvector)::ok
#endif

  do j=1,np
     ksink=-idp(ind_part(j))
     ok(j)=(oksink_all(ksink)==0)
     if(.not. ok(j))then
   ksink_new=oksink_all(ksink)
   idp(ind_part(j))=-ksink_new
   mp(ind_part(j))=msink(ksink_new)
   xp(ind_part(j),1)=xsink(ksink_new,1)
   vp(ind_part(j),1)=vsink(ksink_new,1)
#if NDIM>1
   xp(ind_part(j),2)=xsink(ksink_new,2)
   vp(ind_part(j),2)=vsink(ksink_new,2)
#endif
#if NDIM>2
   xp(ind_part(j),3)=xsink(ksink_new,3)
   vp(ind_part(j),3)=vsink(ksink_new,3)
#endif
     endif
  end do

  ! Remove particles from parent linked list
  call remove_list(ind_part,ind_grid_part,ok,np)
  call add_free_cond(ind_part,ok,np)
end subroutine kjhan_kill_sink
!################################################################
!################################################################
!################################################################
!################################################################
subroutine kjhan_create_cloud(ilevel)
  use pm_commons
  use amr_commons
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel
  !------------------------------------------------------------------------
  ! This routine creates a cloud of test particle around each sink particle.
  !------------------------------------------------------------------------
  integer::igrid,jgrid,ipart,jpart,next_part,info
  integer::i,ig,ip,npart1,npart2,icpu,nx_loc,ncloud,ncloud_needed,ii,jj,kk
  real(dp)::dx_min,rmax,xx,yy,zz,rr
#ifndef _OPENMP
  integer,dimension(1:nvector),save::ind_grid,ind_part,ind_grid_part
#else
  integer,target, allocatable:: Pind_grid(:,:),Pind_part(:,:),Pind_grid_part(:,:)
  integer,pointer :: ind_grid(:),ind_part(:),ind_grid_part(:)
  integer, dimension(:), allocatable:: nparticles, ptrhead
  integer:: nthreads,mythread,npart3
  common /omp1_threads/ mythread
!$omp threadprivate(/omp1_threads/)
  common /omp_c_c/ ind_grid, ind_grid_part, ind_part
!$omp threadprivate(/omp_c_c/)
#endif

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  if(nsinkmax>0)then
     if(.not.allocated(canonical_sink_part))allocate(canonical_sink_part(nsinkmax))
     canonical_sink_part=0
  endif

  if(cosmo.and.pic.and.npartmax_auto)then
     ! Cloud creation below may run in an OpenMP region.  Count its complete
     ! demand first and grow here, before entering that region, so remove_free
     ! never has to reallocate while threads are active.
     dx_min=(boxlen/dble(icoarse_max-icoarse_min+1))*0.5D0**nlevelmax/aexp
     rmax=4.0D0*dx_min
     xx=0d0; yy=0d0; zz=0d0
     ncloud=0
#if NDIM==3
  do kk=-8,8
     zz=dble(kk)*dx_min/2.0D0
#endif
#if NDIM>1
     do jj=-8,8
        yy=dble(jj)*dx_min/2.0D0
#endif
        do ii=-8,8
           xx=dble(ii)*dx_min/2.0D0
           rr=sqrt(xx*xx+yy*yy+zz*zz)
           if(rr<=rmax)ncloud=ncloud+1
        end do
#if NDIM>1
     end do
#endif
#if NDIM==3
  end do
#endif
     ! kjhan_kill_cloud leaves one canonical particle per sink. Do not scan
     ! headl here: its local/virtual representation can duplicate particles.
     ! The cloud demand is therefore the global sink count times the number
     ! of non-central cloud particles.
     ncloud_needed=nsink*(ncloud-1)
     if(ncloud_needed>numbp_free)then
        call grow_particle_bundle(npartmax-numbp_free+ncloud_needed)
     endif
  endif
#ifdef _OPENMP
!$omp parallel shared(nthreads)
  mythread = omp_get_thread_num()
  if(mythread.eq.0) nthreads = omp_get_num_threads()
!$omp end parallel
  allocate(nparticles(0:nthreads-1), ptrhead(0:nthreads-1))
  allocate(Pind_grid(1:nvector,0:nthreads-1))
  allocate(Pind_part(1:nvector,0:nthreads-1))
  allocate(Pind_grid_part(1:nvector,0:nthreads-1))
!$omp parallel
  ind_grid => Pind_grid(:, mythread)
  ind_part => Pind_part(:, mythread)
  ind_grid_part => Pind_grid_part(:, mythread)
!$omp end parallel
#endif

  ! Gather sink particles only.

  ! Loop over cpus
  do icpu=1,ncpu
     if(numbl(icpu,ilevel).eq.0) goto 101
     igrid=headl(icpu,ilevel)
#ifdef _OPENMP
     call pthreadLinkedList(headl(icpu,ilevel), numbl(icpu,ilevel), nthreads, nparticles, ptrhead, next)
!$omp parallel private(igrid,jgrid,npart1,npart2,npart3,ipart, jpart,next_part,ip,ig)
     ig=0
     ip=0
     npart3 = nparticles(mythread)
     igrid = ptrhead(mythread)
     do jgrid=1,npart3
#else
     ig=0
     ip=0
     ! Loop over grids
     do jgrid=1,numbl(icpu,ilevel)
#endif
        npart1=numbp(igrid)  ! Number of particles in the grid
        npart2=0

        ! Count sink particles
        if(npart1>0)then
           ipart=headp(igrid)
           ! Loop over particles
           do jpart=1,npart1
              ! Save next particle   <--- Very important !!!
              next_part=nextp(ipart)
              if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
                 npart2=npart2+1
              endif
              ipart=next_part  ! Go to next particle
           end do
        endif

        ! Gather sink particles
        if(npart2>0)then
           ig=ig+1
           ind_grid(ig)=igrid
           ipart=headp(igrid)
           ! Loop over particles
           do jpart=1,npart1
              ! Save next particle   <--- Very important !!!
              next_part=nextp(ipart)
              ! Select only sink particles
              if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
                 if(ig==0)then
                    ig=1
                    ind_grid(ig)=igrid
                 end if
                 ip=ip+1
                 ind_part(ip)=ipart
                 ind_grid_part(ip)=ig
              endif
              if(ip==nvector)then
                 call kjhan_mk_cloud(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
                 ip=0
                 ig=0
              end if
              ipart=next_part  ! Go to next particle
           end do
           ! End loop over particles
        end if

        igrid=next(igrid)   ! Go to next grid
     end do
     ! End loop over grids
     if(ip>0) then
     call kjhan_mk_cloud(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
     endif
!$omp end parallel
101  end do
  ! End loop over cpus
#ifdef _OPENMP
  deallocate(nparticles, ptrhead)
  deallocate(Pind_part, Pind_grid, Pind_grid_part)
#endif

111 format('  +Entering kjhan_create_cloud for level ',I2)

end subroutine kjhan_create_cloud
!################################################################
!################################################################
!################################################################
!################################################################
subroutine kjhan_mk_cloud(ind_grid,ind_part,ind_grid_part,ng,np,ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH
  implicit none
  integer::ng,np,ilevel
  integer,dimension(1:nvector)::ind_grid
  integer,dimension(1:nvector)::ind_grid_part,ind_part
  !-----------------------------------------------------------------------
  ! This routine is called by subroutine create_cloud.
  !-----------------------------------------------------------------------
  logical::error
  integer(i8b):: ksink
  integer::j,isink,ii,jj,kk,ind,idim,nx_loc,ncloud
  real(dp)::dx_loc,scale,dx_min,xx,yy,zz,rr,rmax
  ! Particle-based arrays
#ifndef _OPENMP
  integer ,dimension(1:nvector),save::ind_cloud
  logical ,dimension(1:nvector),save::ok_true=.true.
#else
  integer ,dimension(1:nvector)::ind_cloud
  logical ,dimension(1:nvector)::ok_true=.true.
#endif
  real(dp)::vol_min,dx
  integer::i,ijk,nall

  ! Mesh spacing in that level
  dx_loc=0.5D0**ilevel
  nx_loc=(icoarse_max-icoarse_min+1)
  scale=boxlen/dble(nx_loc)
  dx_min=scale*0.5D0**nlevelmax/aexp
  rmax=4.0D0*dx_min

  xx=0.0; yy=0.0;zz=0.0
  ncloud=0
#if NDIM==3
  do kk=-8,8
     zz=dble(kk)*dx_min/2.0
#endif
#if NDIM>1
     do jj=-8,8
   yy=dble(jj)*dx_min/2.0
#endif
   do ii=-8,8
      xx=dble(ii)*dx_min/2.0
      rr=sqrt(xx*xx+yy*yy+zz*zz)
      if(rr<=rmax)ncloud=ncloud+1
   end do
#if NDIM>1
     end do
#endif
#if NDIM==3
  end do
#endif

  if(nsinkmax>0)then
     if(.not.allocated(canonical_sink_part))allocate(canonical_sink_part(nsinkmax))
     do j=1,np
        ksink=-idp(ind_part(j))
        if(ksink>=1 .and. ksink<=nsink)canonical_sink_part(ksink)=ind_part(j)
     enddo
  endif



#if NDIM==3
  do kk=-8,8
     zz=dble(kk)*dx_min/2.0
#endif
#if NDIM>1
     do jj=-8,8
   yy=dble(jj)*dx_min/2.0
#endif
   do ii=-8,8
      xx=dble(ii)*dx_min/2.0
      rr=sqrt(xx*xx+yy*yy+zz*zz)
      if(rr>0.and.rr<=rmax)then
!$omp critical
         call remove_free(ind_cloud,np)
         call add_list(ind_cloud,ind_grid_part,ok_true,np)
!$omp end critical
         do j=1,np
       ksink=-idp(ind_part(j))
       idp(ind_cloud(j))=-ksink
       tp (ind_cloud(j))=0.0d0
       ptypep(ind_cloud(j))=PTYPE_SINK
       levelp(ind_cloud(j))=levelmin
       mp(ind_cloud(j))=msink(ksink)/dble(ncloud)
       xp(ind_cloud(j),1)=xp(ind_part(j),1)+xx
       vp(ind_cloud(j),1)=vsink(ksink,1)
#if NDIM>1
       xp(ind_cloud(j),2)=xp(ind_part(j),2)+yy
       vp(ind_cloud(j),2)=vsink(ksink,2)
#endif
#if NDIM>2
       xp(ind_cloud(j),3)=xp(ind_part(j),3)+zz
       vp(ind_cloud(j),3)=vsink(ksink,3)
#endif
         end do
      end if
   end do
#if NDIM>1
     end do
#endif
#if NDIM>2
  end do
#endif

  ! Reduce sink particle mass
  do j=1,np
     ksink=-idp(ind_part(j))
     mp(ind_part(j))=msink(ksink)/dble(ncloud)
     vp(ind_part(j),1)=vsink(ksink,1)
     vp(ind_part(j),2)=vsink(ksink,2)
     vp(ind_part(j),3)=vsink(ksink,3)
  end do

end subroutine kjhan_mk_cloud
!################################################################
!################################################################
!################################################################
!################################################################
subroutine kjhan_kill_cloud(ilevel)
  use pm_commons
  use amr_commons
  implicit none
  integer::ilevel
  !------------------------------------------------------------------------
  ! This routine removes from the list cloud particles and keeps only
  ! sink particles.
  !------------------------------------------------------------------------
  integer::igrid,jgrid,ipart,jpart,next_part
  integer::i,ig,ip,npart1,npart2,icpu,nx_loc
#ifndef _OPENMP
  integer,dimension(1:nvector),save::ind_grid,ind_part,ind_grid_part
#else
  integer,target, allocatable::Pind_grid(:,:),Pind_part(:,:),Pind_grid_part(:,:)
  integer,pointer::ind_grid(:),ind_part(:),ind_grid_part(:)
  integer, dimension(:), allocatable:: nparticles, ptrhead
  integer:: nthreads,mythread,npart3
  common /omp1_threads/ mythread
  common /omp_k_c/ind_part, ind_grid, ind_grid_part
!$omp threadprivate(/omp1_threads/)
!$omp threadprivate(/omp_k_c/)
#endif

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

#ifdef _OPENMP
!$omp parallel
  mythread = omp_get_thread_num()
  if(mythread.eq.0) nthreads = omp_get_num_threads()
!$omp end parallel
  allocate(nparticles(0:nthreads-1), ptrhead(0:nthreads-1))
  allocate(Pind_grid(1:nvector,0:nthreads-1))
  allocate(Pind_part(1:nvector,0:nthreads-1))
  allocate(Pind_grid_part(1:nvector,0:nthreads-1))
!$omp parallel
  ind_grid => Pind_grid(:, mythread)
  ind_part => Pind_part(:, mythread)
  ind_grid_part => Pind_grid_part(:, mythread)
!$omp end parallel
#endif

  ! Gather sink and cloud particles.

  ! Loop over cpus
  do icpu=1,ncpu
     if(numbl(icpu,ilevel).le.0) goto 102
     igrid=headl(icpu,ilevel)
#ifdef _OPENMP
     call pthreadLinkedList(headl(icpu,ilevel), numbl(icpu,ilevel), nthreads, nparticles, ptrhead, next)
!$omp parallel private(npart3,igrid,jgrid,npart1, npart2,ipart,jpart,next_part,ip,ig)
     ig=0
     ip=0
     npart3 = nparticles(mythread)
     igrid = ptrhead(mythread)
     do jgrid=1,npart3
#else
     ig=0
     ip=0
     ! Loop over grids
     do jgrid=1,numbl(icpu,ilevel)
#endif
        npart1=numbp(igrid)  ! Number of particles in the grid
        npart2=0

        ! Count sink and cloud particles
        if(npart1>0)then
           ipart=headp(igrid)
           ! Loop over particles
           do jpart=1,npart1
              ! Save next particle   <--- Very important !!!
              next_part=nextp(ipart)
              if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
                 npart2=npart2+1
              endif
              ipart=next_part  ! Go to next particle
           end do
        endif

        ! Gather sink and cloud particles
        if(npart2>0)then
           ig=ig+1
           ind_grid(ig)=igrid
           ipart=headp(igrid)
           ! Loop over particles
           do jpart=1,npart1
              ! Save next particle   <--- Very important !!!
              next_part=nextp(ipart)
              ! Select only sink particles
              if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
                 if(ig==0)then
                    ig=1
                    ind_grid(ig)=igrid
                 end if
                 ip=ip+1
                 ind_part(ip)=ipart
                 ind_grid_part(ip)=ig
              endif
              if(ip==nvector)then
                 call kjhan_rm_cloud(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
                 ip=0
                 ig=0
              end if
              ipart=next_part  ! Go to next particle
           end do
        ! End loop over particles
        end if
        igrid=next(igrid)   ! Go to next grid
     end do
     ! End loop over grids
     if(ip>0)call kjhan_rm_cloud(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
!$omp end parallel
102  end do

111 format('  +Entering kjhan_kill_cloud for level ',I2)
#ifdef _OPENMP
  deallocate(nparticles, ptrhead)
  deallocate(Pind_grid, Pind_grid_part, Pind_part)
#endif

end subroutine kjhan_kill_cloud
!################################################################
!################################################################
!################################################################
!################################################################
subroutine kjhan_rm_cloud(ind_grid,ind_part,ind_grid_part,ng,np,ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH
  implicit none
  integer::ng,np,ilevel
  integer,dimension(1:nvector)::ind_grid
  integer,dimension(1:nvector)::ind_grid_part,ind_part
  !-----------------------------------------------------------------------
  ! This routine is called by subroutine kill_cloud.
  !-----------------------------------------------------------------------
  logical::error
  integer(i8b):: ksink
  integer::j,isink,ii,jj,kk,ind,idim,nx_loc
  real(dp)::dx_loc,scale,dx_min,xx,yy,zz,rr,r2,r2_eps
  ! Particle-based arrays
#ifndef _OPENMP
  logical,dimension(1:nvector),save::ok
#else
  logical,dimension(1:nvector)::ok
#endif
  integer::i
  real(dp)::dx

  ! Mesh spacing in that level
  dx_loc=0.5D0**ilevel
  nx_loc=(icoarse_max-icoarse_min+1)
  scale=boxlen/dble(nx_loc)
  dx_min=scale*0.5D0**nlevelmax/aexp
  r2_eps=(1d-15*dx_min)**2

  do j=1,np
     ksink=-idp(ind_part(j))
     if(ksink>=1 .and. ksink<=nsink)then
        r2=0d0
        do idim=1,ndim
           r2=r2+(xp(ind_part(j),idim)-xsink(ksink,idim))**2
        end do
        ok(j)=r2>r2_eps
     else
        ! A stale/free slot is not a valid canonical sink or cloud member.
        ok(j)=.true.
     endif
  end do

  ! Remove particles from parent linked list
!$omp critical
  call remove_list(ind_part,ind_grid_part,ok,np)
  call add_free_cond(ind_part,ok,np)
!$omp end critical

end subroutine kjhan_rm_cloud
!################################################################
!################################################################
!################################################################
!################################################################
subroutine bondi_hoyle(ilevel)
  use pm_commons
  use amr_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH , twopi
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel
  !------------------------------------------------------------------------
  ! This routine computes the parameters of Bondi-Hoyle
  ! accretion for sink particles.
  ! It calls routine bondi_veocity and average_density.
  !------------------------------------------------------------------------
  integer::igrid,jgrid,ipart,jpart,next_part,idim,info
  integer::i,ig,ip,npart1,npart2,icpu,nx_loc,isink
  logical::is_canonical
  integer::npack,ip_buf
  real(dp),allocatable,dimension(:)::sink_sbuf,sink_rbuf
  integer(i8b):: ksink
! integer,target, allocatable::Pind_grid(:,:),Pind_part(:,:),Pind_grid_part(:,:)
! integer, pointer:: ind_grid(:), ind_part(:), ind_grid_part(:)
  integer, dimension(1:nvector):: ind_part,ind_grid_part, ind_grid
  common /openmp_b_h/ ind_grid, ind_part, ind_grid_part
!$omp threadprivate(/openmp_b_h/)
  integer, dimension(:), allocatable:: nparticles, ptrhead
  integer:: mythread, nthreads,npart3,ithread
  common /omp1_threads/ mythread
!$omp threadprivate(/omp1_threads/)
  real(dp),allocatable::density_thread(:,:,:)

  real(dp)::r2,dx_loc,dx_min,scale
  real(dp)::dx,factG,pi
  real(dp)::RandNum,phi,Rrand,SS,CC,UU,csound,turb
  integer ,dimension(1:ncpu,1:IRandNumSize)::allseed
  ! Sink-based seeding for CPU-independent jet directions
  integer,dimension(IRandNumSize)::sink_seed
  integer(i8b)::ks1,ks2


  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  ! If necessary, initialize random number generator
  if(localseed(1)==-1)then
     call rans(ncpu,iseed,allseed)
     localseed=allseed(myid,1:IRandNumSize)
  end if

!$omp parallel shared(nthreads)
  mythread = omp_get_thread_num()
  if(mythread.eq.0) nthreads = omp_get_num_threads()
!$omp end parallel
! allocate(Pind_grid(1:nvector, 0: nthreads-1), Pind_part(1:nvector, 0: nthreads-1),Pind_grid_part(1:nvector, 0: nthreads-1))
  allocate(nparticles(0:nthreads-1), ptrhead(0:nthreads-1))
  allocate(density_thread(1:max(nsink,1),1:3+ndim,0:nthreads-1))
  density_thread=0d0
!!$omp parallel
! ind_grid => Pind_grid(:, mythread)
! ind_part => Pind_part(:, mythread)
! ind_grid_part => Pind_grid_part(:, mythread)
!!$omp end parallel

  ! Mesh spacing in that level
  dx_loc=0.5D0**ilevel
  nx_loc=(icoarse_max-icoarse_min+1)
  scale=boxlen/dble(nx_loc)
  dx_min=scale*0.5d0**nlevelmax/aexp

  pi=twopi/2d0
  factG=1
  if(cosmo)factG=3d0/8d0/pi*omega_m*aexp

  ! Reset new sink variables
  v2sink_new=0d0; c2sink_new=0d0; oksink_new=0d0

  ! Gather sink particles only.

  ! Loop over cpus
  do icpu=1,ncpu
     if(numbl(icpu,ilevel).le.0) goto 102
     igrid=headl(icpu,ilevel)
     npart3 = numbl(icpu,ilevel)

     call pthreadLinkedList(headl(icpu,ilevel), numbl(icpu,ilevel), nthreads, nparticles, ptrhead, next)
!$omp parallel private(idim,npart3,igrid,jgrid, npart1, npart2, ipart,jpart,next_part, &
!$omp              isink, r2,ip,ig,ksink,is_canonical)
     npart3 = nparticles(mythread)
     igrid = ptrhead(mythread)

     ig=0
     ip=0
     do jgrid=1,npart3
       npart1=numbp(igrid)  ! Number of particles in the grid
       npart2=0

       ! Count only canonical sink particles. Cloud-only grids must not
       ! consume entries in ind_grid while the canonical list is gathered.
       if(npart1>0)then
          ipart=headp(igrid)
          ! Loop over particles
          do jpart=1,npart1
             ! Save next particle   <--- Very important !!!
             next_part=nextp(ipart)
             is_canonical=.false.
             if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
               ksink=-idp(ipart)
               if(ksink>=1 .and. ksink<=nsink)then
                  if(allocated(canonical_sink_part))then
                     is_canonical=(canonical_sink_part(ksink)==ipart)
                  else
                     r2=0.0
                     do idim=1,ndim
                        r2=r2+(xp(ipart,idim)-xsink(ksink,idim))**2
                     end do
                     is_canonical=(r2==0.0)
                  endif
               end if
             endif
             if(is_canonical)npart2=npart2+1
             ipart=next_part  ! Go to next particle
          end do
       endif

       ! Gather only sink particles
       if(npart2>0)then
          ig=ig+1
          ind_grid(ig)=igrid
          ipart=headp(igrid)
          ! Loop over particles
          do jpart=1,npart1
             ! Save next particle   <--- Very important !!!
             next_part=nextp(ipart)
             ! Select only sink particles
             is_canonical=.false.
             if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
               ksink=-idp(ipart)
               if(ksink>=1 .and. ksink<=nsink)then
                  if(allocated(canonical_sink_part))then
                     is_canonical=(canonical_sink_part(ksink)==ipart)
                  else
                     r2=0.0
                     do idim=1,ndim
                        r2=r2+(xp(ipart,idim)-xsink(ksink,idim))**2
                     end do
                     is_canonical=(r2==0.0)
                  endif
               endif
               if(is_canonical)then
                  if(ig==0)then
                     ig=1
                     ind_grid(ig)=igrid
                  end if
                  ip=ip+1
                  ind_part(ip)=ipart
                  ind_grid_part(ip)=ig
               endif
            endif
           if(ip==nvector)then
             call kjhan_bondi_velocity(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
             ip=0
             ig=0
           end if
           ipart=next_part  ! Go to next particle
        end do
        ! End loop over particles
      end if

      igrid=next(igrid)   ! Go to next grid
    end do
    ! End loop over grids
    if(ip>0)call kjhan_bondi_velocity(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
!$omp end parallel
102  end do
  ! End loop over cpus

  if(nsink>0)then
#ifndef WITHOUTMPI
     npack = 3*nsink
     allocate(sink_sbuf(1:npack), sink_rbuf(1:npack))
     ip_buf = 0
     sink_sbuf(ip_buf+1:ip_buf+nsink) = oksink_new(1:nsink); ip_buf = ip_buf + nsink
     sink_sbuf(ip_buf+1:ip_buf+nsink) = c2sink_new(1:nsink); ip_buf = ip_buf + nsink
     sink_sbuf(ip_buf+1:ip_buf+nsink) = v2sink_new(1:nsink); ip_buf = ip_buf + nsink
     call MPI_ALLREDUCE(sink_sbuf, sink_rbuf, npack, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
     ip_buf = 0
     oksink_all=0d0; c2sink_all=0d0; v2sink_all=0d0
     oksink_all(1:nsink) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
     c2sink_all(1:nsink) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
     v2sink_all(1:nsink) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
     deallocate(sink_sbuf, sink_rbuf)
#else
     oksink_all=oksink_new
     c2sink_all=c2sink_new
     v2sink_all=v2sink_new
#endif
  endif

!!$omp parallel do private(isink)
  do isink=1,nsink
     if(oksink_all(isink)==1d0)then
       c2sink(isink)=c2sink_all(isink)
       v2sink(isink)=v2sink_all(isink)
       ! Compute sink radius
       r2sink(isink)=(factG*msink(isink)/(v2sink(isink)+c2sink(isink)))**2
       !r2sink(isink)=(factG*msink(isink)/(c2sink(isink)))**2

       ! If radius is far smaller than the resolution, spurious velocity
       ! must not be taken into account
       !if (sqrt(r2sink(isink)) .lt. dx_min/4d0) then
       !   r2sink(isink)=(factG*msink(isink)/c2sink(isink))**2
       !endif

       r2k(isink)   =min(max(r2sink(isink),(dx_min/4.0)**2),(2.*dx_min)**2)
     endif
  end do

  ! Gather sink and cloud particles.
  wdens=0d0; wvol =0d0; wc2=0d0; wmom=0d0; jsink_new=0d0

  ! Loop over cpus
  do icpu=1,ncpu
     if(numbl(icpu,ilevel) .le. 0) goto 12
     npart3 = numbl(icpu,ilevel)
     igrid=headl(icpu,ilevel)
#ifndef OMP_TEST
     call pthreadLinkedList(headl(icpu,ilevel), numbl(icpu,ilevel), nthreads, nparticles, ptrhead, next)
!$omp parallel private(igrid,npart3,jgrid, npart1, npart2,ipart,jpart,next_part,ip,ig)
     npart3 = nparticles(mythread)
     igrid = ptrhead(mythread)
#endif
     ig=0
     ip=0
     do jgrid=1,npart3
        npart1=numbp(igrid)  ! Number of particles in the grid
        npart2=0
        ! Count sink and cloud particles
        if(npart1>0)then
           ipart=headp(igrid)
           ! Loop over particles
           do jpart=1,npart1
              ! Save next particle   <--- Very important !!!
              next_part=nextp(ipart)
              if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
                 npart2=npart2+1
              endif
              ipart=next_part  ! Go to next particle
           end do
        endif

        ! Gather sink and cloud particles
        if(npart2>0)then
           ig=ig+1
           ind_grid(ig)=igrid
           ipart=headp(igrid)
           ! Loop over particles
           do jpart=1,npart1
              ! Save next particle   <--- Very important !!!
              next_part=nextp(ipart)
              ! Select only sink particles
              if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
                 if(ig==0)then
                    ig=1
                    ind_grid(ig)=igrid
                 end if
                 ip=ip+1
                 ind_part(ip)=ipart
                 ind_grid_part(ip)=ig
              endif
              if(ip==nvector)then
                 call kjhan_average_density(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel, &
                      & density_thread(:,:,mythread))
                 if((.not.random_jet)) call kjhan_jet_AGN(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
                 ip=0
                 ig=0
              end if
              ipart=next_part  ! Go to next particle
           end do
           ! End loop over particles
        end if

        igrid=next(igrid)   ! Go to next grid
     end do
     ! End loop over grids
     if(ip>0)call kjhan_average_density(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel, &
          & density_thread(:,:,mythread))
     if(ip>0 .and.(.not.random_jet)) call kjhan_jet_AGN(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
#ifndef OMP_TEST
!$omp end parallel
#endif
12  end do
  ! End loop over cpus

  ! Deterministic reduction of thread-private cloud samples.  Keeping the
  ! particle interpolation outside a global critical lets independent sink
  ! clouds progress concurrently.
  wdens=0d0; wvol=0d0; wc2=0d0; wmom=0d0
  !$omp parallel do schedule(static) private(isink,ithread)
  do isink=1,nsink
     do ithread=0,nthreads-1
        wdens(isink)=wdens(isink)+density_thread(isink,1,ithread)
        wvol (isink)=wvol (isink)+density_thread(isink,2,ithread)
        wc2  (isink)=wc2  (isink)+density_thread(isink,3,ithread)
        wmom(isink,1:ndim)=wmom(isink,1:ndim) &
             & +density_thread(isink,4:3+ndim,ithread)
     end do
  end do
  !$omp end parallel do
  deallocate(density_thread)

  if(random_jet)then
     if(myid==1)then
   do isink=1,nsink
      ! Sink-based seed for CPU-independent jet directions
      ks1 = int(idsink(isink), i8b) * 2654435761_i8b
      ks2 = int(nstep_coarse, i8b) * 1103515245_i8b + 54321_i8b
      sink_seed(1) = int(IAND(ks1, 4095_i8b))
      sink_seed(2) = int(IAND(ISHFT(ks1,-12), 4095_i8b))
      sink_seed(3) = int(IAND(ks2, 4095_i8b))
      sink_seed(4) = int(IAND(ks1+ks2, 4095_i8b))
      ! Random directions
      call ranf(sink_seed,RandNum)
      SS =(RandNum-0.5)*2.
      call ranf(sink_seed,RandNum)
      phi=(RandNum-0.5)*2.*pi
      call ranf(sink_seed,RandNum)
      UU =RandNum
      Rrand=UU**(1./3.)
      CC=Rrand*sqrt(1.-SS**2.)
      jsink_new(isink,1)=CC*cos(phi)
      jsink_new(isink,2)=CC*sin(phi)
      jsink_new(isink,3)=Rrand*SS
   enddo
     endif
  endif

  if(nsink>0)then
#ifndef WITHOUTMPI
     ! Pack 9 fields: wdens(1)+wvol(1)+wc2(1)+wmom(3)+jsink(3)
     npack = (3+2*ndim)*nsink
     allocate(sink_sbuf(1:npack), sink_rbuf(1:npack))
     ip_buf = 0
     sink_sbuf(ip_buf+1:ip_buf+nsink) = wdens(1:nsink);     ip_buf = ip_buf + nsink
     sink_sbuf(ip_buf+1:ip_buf+nsink) = wvol(1:nsink);      ip_buf = ip_buf + nsink
     sink_sbuf(ip_buf+1:ip_buf+nsink) = wc2(1:nsink);       ip_buf = ip_buf + nsink
     do idim=1,ndim
        sink_sbuf(ip_buf+1:ip_buf+nsink) = wmom(1:nsink,idim); ip_buf = ip_buf + nsink
     end do
     do idim=1,ndim
        sink_sbuf(ip_buf+1:ip_buf+nsink) = jsink_new(1:nsink,idim); ip_buf = ip_buf + nsink
     end do
     call MPI_ALLREDUCE(sink_sbuf, sink_rbuf, npack, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
     ip_buf = 0
     wdens_new=0d0; wvol_new=0d0; wc2_new=0d0; wmom_new=0d0; jsink_all=0d0
     wdens_new(1:nsink) = sink_rbuf(ip_buf+1:ip_buf+nsink);  ip_buf = ip_buf + nsink
     wvol_new(1:nsink)  = sink_rbuf(ip_buf+1:ip_buf+nsink);  ip_buf = ip_buf + nsink
     wc2_new(1:nsink)   = sink_rbuf(ip_buf+1:ip_buf+nsink);  ip_buf = ip_buf + nsink
     do idim=1,ndim
        wmom_new(1:nsink,idim) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
     end do
     do idim=1,ndim
        jsink_all(1:nsink,idim) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
     end do
     deallocate(sink_sbuf, sink_rbuf)
#else
     wdens_new=wdens
     wvol_new=wvol
     wc2_new =wc2
     wmom_new=wmom
     jsink_all=jsink_new
#endif
  endif

!!$omp parallel do private(isink,i)
  do isink=1,nsink
     weighted_density(isink,ilevel)=wdens_new(isink)
     weighted_volume (isink,ilevel)=wvol_new (isink)
     weighted_momentum(isink,ilevel,1:ndim)=wmom_new(isink,1:ndim)
     weighted_c2     (isink,ilevel)=wc2_new  (isink)
     do i=1,ndim
        jsink(isink,i)=jsink(isink,i)+jsink_all(isink,i)
     enddo
  end do

111 format('  +Entering bondi_hoyle for level ',I2)
#ifdef _OPENMP
  deallocate(nparticles, ptrhead)
! deallocate(Pind_grid, Pind_grid_part, Pind_part )
#endif

end subroutine bondi_hoyle
!################################################################
!################################################################
!################################################################
!################################################################
subroutine kjhan_bondi_velocity(ind_grid,ind_part,ind_grid_part,ng,np,ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH
#include "amr_index.h"
  implicit none
  integer::ng,np,ilevel
  integer,dimension(1:nvector)::ind_grid
  integer,dimension(1:nvector)::ind_grid_part,ind_part
  !-----------------------------------------------------------------------
  ! This routine is called by subroutine bondi_hoyle.
  ! It computes the gas velocity and soud speed in the cell
  ! each sink particle sits in.
  !-----------------------------------------------------------------------
  integer::i,j,jbad,idim,nx_loc,isink
  integer(i8b):: ksink
  real(dp)::xxx,mmm,r2,v2,c2,d,u,v,w,e,bx1,bx2,by1,by2,bz1,bz2
  real(dp)::dx,dx_loc,scale,vol_loc
  logical::error
  ! Grid based arrays
#ifndef _OPENMP
  real(dp),dimension(1:nvector,1:ndim),save::x0
  integer ,dimension(1:nvector),save::ind_cell
  integer ,dimension(1:nvector,1:threetondim),save::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim),save::nbors_father_grids
  ! Particle based arrays
  integer,dimension(1:nvector),save::igrid_son,ind_son
  integer,dimension(1:nvector),save::list1
  logical,dimension(1:nvector),save::ok
  real(dp),dimension(1:nvector),save::meff
  real(dp),dimension(1:nvector,1:ndim),save::x
  integer ,dimension(1:nvector,1:ndim),save::id,igd,icd
  integer ,dimension(1:nvector),save::igrid,icell,indp,kg
#else
  real(dp),dimension(1:nvector,1:ndim)::x0
  integer ,dimension(1:nvector)::ind_cell
  integer ,dimension(1:nvector,1:threetondim)::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim)::nbors_father_grids
  ! Particle based arrays
  integer,dimension(1:nvector)::igrid_son,ind_son
  integer,dimension(1:nvector)::list1
  logical,dimension(1:nvector)::ok
  real(dp),dimension(1:nvector)::meff
  real(dp),dimension(1:nvector,1:ndim)::x
  integer ,dimension(1:nvector,1:ndim)::id,igd,icd
  integer ,dimension(1:nvector)::igrid,icell,indp,kg
#endif
  real(dp),dimension(1:3)::skip_loc
  real(dp)::dx_min,vol_min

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
  dx_min=scale*0.5d0**nlevelmax/aexp

#if NDIM==3
  ! Lower left corner of 3x3x3 grid-cube
  do idim=1,ndim
     do i=1,ng
       x0(i,idim)=xg(ind_grid(i),idim)-3.0D0*dx
     end do
  end do

  ! Gather 27 neighboring father cells (should be present anytime !)
  do i=1,ng
     ind_cell(i)=father(ind_grid(i))
  end do
  call get3cubefather(ind_cell,nbors_father_cells,nbors_father_grids,ng,ilevel)

  ! Rescale position at level ilevel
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

  ! Check for illegal moves
  error=.false.
  jbad=0
  do idim=1,ndim
     do j=1,np
       if(x(j,idim)<=0.0D0.or.x(j,idim)>=6.0D0)then
          error=.true.
          if(jbad==0)jbad=j
       endif
     end do
  end do
  if(error)then
     write(*,*)'problem in kjhan_bondi_velocity'
     write(*,*)ilevel,ng,np
     write(*,*)-idp(ind_part(jbad))
     write(*,*)x(jbad,1:3)
     write(*,*)vp(ind_part(jbad),1:3)
     stop
  end if

  ! NGP at level ilevel
  do idim=1,ndim
     do j=1,np
       id(j,idim)=x(j,idim)
     end do
  end do

   ! Compute parent grids
  do idim=1,ndim
     do j=1,np
       igd(j,idim)=id(j,idim)/2
     end do
  end do
  do j=1,np
     kg(j)=1+igd(j,1)+3*igd(j,2)+9*igd(j,3)
  end do
  do j=1,np
     igrid(j)=son(nbors_father_cells(ind_grid_part(j),kg(j)))
  end do

  ! Check if particles are entirely in level ilevel
  ok(1:np)=.true.
  do j=1,np
     ok(j)=ok(j).and.igrid(j)>0
  end do

  ! Compute parent cell position
  do idim=1,ndim
     do j=1,np
   if(ok(j))then
      icd(j,idim)=id(j,idim)-2*igd(j,idim)
   end if
     end do
  end do
  do j=1,np
     if(ok(j))then
       icell(j)=1+icd(j,1)+2*icd(j,2)+4*icd(j,3)
     end if
  end do

  ! Compute parent cell adress
  do j=1,np
     if(ok(j))then
       indp(j)=ICELL_OF(igrid(j),icell(j))
     end if
  end do

  ! Gather hydro variables
!!$omp critical
  do j=1,np
     if(ok(j))then
       d=uold(indp(j),1)
       u=uold(indp(j),2)/d
       v=uold(indp(j),3)/d
       w=uold(indp(j),4)/d
       e=uold(indp(j),5)/d
#ifdef SOLVERmhd
       bx1=uold(indp(j),6)
       by1=uold(indp(j),7)
       bz1=uold(indp(j),8)
       bx2=uold(indp(j),nvar+1)
       by2=uold(indp(j),nvar+2)
       bz2=uold(indp(j),nvar+3)
       e=e-0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)/d
#endif
       ksink=-idp(ind_part(j))
       v2=(u**2+v**2+w**2)
       e=e-0.5d0*v2
       c2=MAX(gamma*(gamma-1.0)*e,smallc**2)
       ! Relative velocity of the gas in regards of the sink
       u=u-vsink(ksink,1)
       v=v-vsink(ksink,2)
       w=w-vsink(ksink,3)
       v2=(u**2+v**2+w**2)
       v2sink_new(ksink)=v2
       c2sink_new(ksink)=c2
       oksink_new(ksink)=1d0
     endif
  end do
!!$omp end critical

#endif

end subroutine kjhan_bondi_velocity
!################################################################
!################################################################
!################################################################
!################################################################
subroutine kjhan_average_density(ind_grid,ind_part,ind_grid_part,ng,np,ilevel, &
     & density_thread)
  use amr_commons
  use pm_commons
  use hydro_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH
#include "amr_index.h"
  implicit none
  integer, intent(in)::ng,np,ilevel
  integer,dimension(1:nvector), intent(in)::ind_grid
  integer,dimension(1:nvector), intent(in)::ind_grid_part,ind_part
  real(dp),dimension(1:max(nsink,1),1:3+ndim),intent(inout)::density_thread
  !-----------------------------------------------------------------------
  ! This routine is called by subroutine bondi_hoyle. Each cloud particle
  ! reads up the value of density, sound speed and velocity from its
  ! position in the grid.
  !-----------------------------------------------------------------------
  logical::error
  integer::i,j,ind,idim,nx_loc,isink
  integer(i8b):: ksink
  real(dp)::dx,length,scale,weight,r2
  ! Grid-based arrays
  real(dp),dimension(1:nvector,1:ndim)::x0
  integer ,dimension(1:nvector)::ind_cell
  integer ,dimension(1:nvector,1:threetondim)::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim)::nbors_father_grids
  ! Particle-based arrays
  logical ,dimension(1:nvector)::ok
  real(dp),dimension(1:nvector)::dgas,ugas,vgas,wgas,c2gas
  real(dp),dimension(1:nvector,1:ndim)::x,dd,dg
  integer ,dimension(1:nvector,1:ndim)::ig,id,igg,igd,icg,icd
  real(dp),dimension(1:nvector,1:twotondim)::vol
  integer ,dimension(1:nvector,1:twotondim)::igrid,icell,indp,kg
  real(dp),dimension(1:3)::skip_loc
  real(dp)::u,v,w,d,e,v2,c2
  real(dp)::bx1,bx2,by1,by2,bz1,bz2

  ! Mesh spacing in that level
  dx=0.5D0**ilevel
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  if(ndim>0)skip_loc(1)=dble(icoarse_min)
  if(ndim>1)skip_loc(2)=dble(jcoarse_min)
  if(ndim>2)skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)

  ! Lower left corner of 3x3x3 grid-cube
  do idim=1,ndim
     do i=1,ng
       x0(i,idim)=xg(ind_grid(i),idim)-3.0D0*dx
     end do
  end do

  ! Gather 27 neighboring father cells (should be present anytime !)
  do i=1,ng
     ind_cell(i)=father(ind_grid(i))
  end do
  call get3cubefather(ind_cell,nbors_father_cells,nbors_father_grids,ng,ilevel)

  ! Rescale position at level ilevel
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

  ! Check for illegal moves
  error=.false.
  do idim=1,ndim
     do j=1,np
        if(x(j,idim)<0.5D0.or.x(j,idim)>5.5D0)error=.true.
     end do
  end do
  if(error)then
     write(*,*)'problem in average_density'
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
#elif NDIM==2
  do j=1,np
     kg(j,1)=1+igg(j,1)+3*igg(j,2)
     kg(j,2)=1+igd(j,1)+3*igg(j,2)
     kg(j,3)=1+igg(j,1)+3*igd(j,2)
     kg(j,4)=1+igd(j,1)+3*igd(j,2)
  end do
#elif NDIM==3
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

  ! Check if particles are entirely in level ilevel
  ok(1:np)=.true.
  do ind=1,twotondim
     do j=1,np
       ok(j)=ok(j).and.igrid(j,ind)>0
     end do
  end do




  ! If not, rescale position at level ilevel-1
  do idim=1,ndim
     do j=1,np
       if(.not.ok(j))then
          x(j,idim)=x(j,idim)/2.0D0
       end if
    end do
  end do
  ! If not, redo CIC at level ilevel-1
  do idim=1,ndim
     do j=1,np
       if(.not.ok(j))then
          dd(j,idim)=x(j,idim)+0.5D0
          id(j,idim)=dd(j,idim)
          dd(j,idim)=dd(j,idim)-id(j,idim)
          dg(j,idim)=1.0D0-dd(j,idim)
          ig(j,idim)=id(j,idim)-1
       end if
    end do
  end do
 ! Compute parent cell position
  do idim=1,ndim
     do j=1,np
       if(ok(j))then
          icg(j,idim)=ig(j,idim)-2*igg(j,idim)
          icd(j,idim)=id(j,idim)-2*igd(j,idim)
       else
          icg(j,idim)=ig(j,idim)
          icd(j,idim)=id(j,idim)
       end if
    end do
  end do


#if NDIM==1
  do j=1,np
     icell(j,1)=1+icg(j,1)
     icell(j,2)=1+icd(j,1)
  end do
#elif NDIM==2
  do j=1,np
     if(ok(j))then
       icell(j,1)=1+icg(j,1)+2*icg(j,2)
       icell(j,2)=1+icd(j,1)+2*icg(j,2)
       icell(j,3)=1+icg(j,1)+2*icd(j,2)
       icell(j,4)=1+icd(j,1)+2*icd(j,2)
     else
       icell(j,1)=1+icg(j,1)+3*icg(j,2)
       icell(j,2)=1+icd(j,1)+3*icg(j,2)
       icell(j,3)=1+icg(j,1)+3*icd(j,2)
       icell(j,4)=1+icd(j,1)+3*icd(j,2)
     end if
  end do
#elif NDIM==3
  do j=1,np
     if(ok(j))then
       icell(j,1)=1+icg(j,1)+2*icg(j,2)+4*icg(j,3)
       icell(j,2)=1+icd(j,1)+2*icg(j,2)+4*icg(j,3)
       icell(j,3)=1+icg(j,1)+2*icd(j,2)+4*icg(j,3)
       icell(j,4)=1+icd(j,1)+2*icd(j,2)+4*icg(j,3)
       icell(j,5)=1+icg(j,1)+2*icg(j,2)+4*icd(j,3)
       icell(j,6)=1+icd(j,1)+2*icg(j,2)+4*icd(j,3)
       icell(j,7)=1+icg(j,1)+2*icd(j,2)+4*icd(j,3)
       icell(j,8)=1+icd(j,1)+2*icd(j,2)+4*icd(j,3)
     else
       icell(j,1)=1+icg(j,1)+3*icg(j,2)+9*icg(j,3)
       icell(j,2)=1+icd(j,1)+3*icg(j,2)+9*icg(j,3)
       icell(j,3)=1+icg(j,1)+3*icd(j,2)+9*icg(j,3)
       icell(j,4)=1+icd(j,1)+3*icd(j,2)+9*icg(j,3)
       icell(j,5)=1+icg(j,1)+3*icg(j,2)+9*icd(j,3)
       icell(j,6)=1+icd(j,1)+3*icg(j,2)+9*icd(j,3)
       icell(j,7)=1+icg(j,1)+3*icd(j,2)+9*icd(j,3)
       icell(j,8)=1+icd(j,1)+3*icd(j,2)+9*icd(j,3)
     end if
  end do
#endif

  ! Compute parent cell adresses
  do ind=1,twotondim
     do j=1,np
       if(ok(j))then
         indp(j,ind)=ICELL_OF(igrid(j,ind),icell(j,ind))
       else
         indp(j,ind)=nbors_father_cells(ind_grid_part(j),icell(j,ind))
       end if
     end do
  end do

  ! Compute cloud volumes
#if NDIM==1
  do j=1,np
     vol(j,1)=dg(j,1)
     vol(j,2)=dd(j,1)
  end do
#elif NDIM==2
  do j=1,np
     vol(j,1)=dg(j,1)*dg(j,2)
     vol(j,2)=dd(j,1)*dg(j,2)
     vol(j,3)=dg(j,1)*dd(j,2)
     vol(j,4)=dd(j,1)*dd(j,2)
  end do
#elif NDIM==3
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

  ! Gather gas density
  dgas(1:np)=0.0D0
  ugas(1:np)=0.0D0
  vgas(1:np)=0.0D0
  wgas(1:np)=0.0D0
  c2gas(1:np)=0.0D0
  do ind=1,twotondim
     do j=1,np
        dgas(j)=dgas(j)+uold(indp(j,ind),1)*vol(j,ind)
        d=uold(indp(j,ind),1)
        u=uold(indp(j,ind),2)/d
        v=uold(indp(j,ind),3)/d
        w=uold(indp(j,ind),4)/d
        e=uold(indp(j,ind),5)/d
#ifdef SOLVERmhd
        bx1=uold(indp(j,ind),6)
        by1=uold(indp(j,ind),7)
        bz1=uold(indp(j,ind),8)
        bx2=uold(indp(j,ind),nvar+1)
        by2=uold(indp(j,ind),nvar+2)
        bz2=uold(indp(j,ind),nvar+3)
        e=e-0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)/d
#endif
        v2=(u**2+v**2+w**2)
        e=e-0.5d0*v2
        c2=MAX(gamma*(gamma-1.0)*e,smallc**2)
        ! --------------------------
        ! Volume-weighted quantities
        ! (if you change this, be sure to renormalize
        ! correctly these quantities in grow_bondi)
        ! --------------------------
        !ugas(j)=ugas(j)+u*vol(j,ind)
        !vgas(j)=vgas(j)+v*vol(j,ind)
        !wgas(j)=wgas(j)+w*vol(j,ind)
        !c2gas(j)=c2gas(j)+c2*vol(j,ind)
        ! --------------------------
        ! Mass-weighted quantities
        ! --------------------------
        ugas(j)=ugas(j)+d*u*vol(j,ind)
        vgas(j)=vgas(j)+d*v*vol(j,ind)
        wgas(j)=wgas(j)+d*w*vol(j,ind)
        c2gas(j)=c2gas(j)+d*c2*vol(j,ind)
     end do
  end do
  do j=1,np
     ksink=-idp(ind_part(j))
     r2=0d0
     do idim=1,ndim
        r2=r2+(xp(ind_part(j),idim)-xsink(ksink,idim))**2
     end do
     weight=exp(-r2/r2k(ksink))
     density_thread(ksink,1)=density_thread(ksink,1)+weight*dgas(j)
     density_thread(ksink,2)=density_thread(ksink,2)+weight
     density_thread(ksink,3)=density_thread(ksink,3)+weight*c2gas(j)
     density_thread(ksink,4)=density_thread(ksink,4)+weight*ugas(j)
#if NDIM>1
     density_thread(ksink,5)=density_thread(ksink,5)+weight*vgas(j)
#endif
#if NDIM>2
     density_thread(ksink,6)=density_thread(ksink,6)+weight*wgas(j)
#endif
  end do

end subroutine kjhan_average_density
!################################################################
!################################################################
!################################################################
!################################################################
subroutine grow_bondi(ilevel)
  use snrt_agn_efficiency, only: snrt_transport_selected
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pm_commons
  use amr_commons
  use hydro_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH, twopi
  use omp_lib, ONLY: omp_get_thread_num, omp_get_num_threads, omp_lock_kind, &
       & omp_init_lock
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel
  !------------------------------------------------------------------------
  ! This routine performs Bondi-Hoyle accretion of the gas onto
  ! sink particles. On exit, sink mass and velocity are modified.
  !------------------------------------------------------------------------
  integer::igrid,jgrid,ipart,jpart,next_part,idim,info
  integer::i,ig,ip,npart1,npart2,icpu,nx_loc,isink,ilun
  integer::npack,ip_buf
  real(dp),allocatable,dimension(:)::sink_sbuf,sink_rbuf
  real(dp),dimension(1:3)::velocity
  integer,dimension(1:nvector)::ind_grid,ind_part,ind_grid_part
  real(dp)::r2,density,volume
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,scale_m
  integer::ind,ivar,channel
  real(dp)::alpha,d_star,pi,factG,c2mean,nfloor,sigmav2,v2mean
  real(dp)::ZZ1,ZZ2,r_lso,epsilon_r,onethird
  real(dp),dimension(1:3)::xdum,vdum,jdum
  real(dp)::dmaccdum,cdum,vvdum,dmEdddum,mbhdum,ddum,fourpi,prefact
  integer:: mythread, nthreads,npart3
  integer,allocatable,dimension(:)::nparticles_omp,ptrhead_omp
  integer,parameter::n_bondi_locks=4096
  integer(omp_lock_kind),save::bondi_cell_locks(1:n_bondi_locks)
  logical,save::bondi_locks_initialized=.false.
  real(dp),allocatable::sink_thread(:,:,:),radiated_new(:),radiated_all(:),mechanical_new(:,:),mechanical_all(:,:)
  integer,allocatable::accretion_error(:),accretion_notice(:,:)
  integer::notice_sum(2),notice_all(2)
  logical,save::notice_reported(2)=.false.
  integer :: scalar_fields(nvar),nscalar,metal_slot,receipt_error,receipt_error_all
  logical :: capture_radiation

  call MPI_BARRIER(MPI_COMM_WORLD,info)

  if(numbtot(1,ilevel)==0)return

  call agn_select_scalar_fields(scalar_fields,nscalar,metal_slot,receipt_error)
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(receipt_error,receipt_error_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
  receipt_error=receipt_error_all
#endif
  if(receipt_error/=0)then
     if(myid==1)write(*,*) 'Invalid accretion constituent layout'
     call clean_stop
  endif
  capture_radiation=.false.
#ifdef SNRT
  capture_radiation=snrt_transport_selected()
#endif

  !$omp parallel shared(nthreads) private(mythread)
     mythread = omp_get_thread_num()
     if(mythread==0) nthreads = omp_get_num_threads()
  !$omp end parallel
  allocate(nparticles_omp(0:nthreads-1), ptrhead_omp(0:nthreads-1))
  allocate(sink_thread(1:max(nsink,1),1:8+ndim,0:nthreads-1))
  sink_thread=0d0
  allocate(accretion_error(0:nthreads-1),accretion_notice(2,0:nthreads-1),radiated_new(nsink),radiated_all(nsink))
  allocate(mechanical_new(3,nsink),mechanical_all(3,nsink))
  mechanical_new=0d0; mechanical_all=0d0
  accretion_notice=0
  accretion_error=0; radiated_new=0d0; radiated_all=0d0
  if(.not.bondi_locks_initialized)then
     do i=1,n_bondi_locks
        call omp_init_lock(bondi_cell_locks(i))
     end do
     bondi_locks_initialized=.true.
  endif
  if(verbose)write(*,111)ilevel

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3d0
  nfloor = omega_b*rhoc/aexp**3*XH/mH/scale_nH

  onethird=1d0/3d0
  fourpi=2d0*twopi
  pi=twopi/2d0
  factG=1
  if(cosmo)factG=3d0/8d0/pi*omega_m*aexp
  prefact=fourpi*6.67d-8*scale_m*1.66d-24/(6.652d-25*3d10)/(scale_m/scale_t)

  ! Reset new sink variables
  msink_new=0d0; vsink_new=0d0; dMBH_coarse_new=0d0; dMEd_coarse_new=0d0; dMsmbh_new=0d0

  ! Set unew to uold for myid cells
  ! Need unew to get initial density before Bondi accreting mass
  !$omp parallel do private(ind,ivar,i)
  do ind=1,twotondim
     do ivar=1,nvar
        do i=1,active(ilevel)%ngrid
           unew(ICELL_OF(active(ilevel)%igrid(i),ind),ivar) = uold(ICELL_OF(active(ilevel)%igrid(i),ind),ivar)
        enddo
     enddo
  enddo

  d_star=0d0
  if (star)d_star=n_star/scale_nH
  ! From km/s to user units: assume a 10 km/s vel disp in the ISM
  sigmav2=(sigmav_max*1d5/scale_v)**2d0

  c_avgptr=0d0;v_avgptr=0d0;d_avgptr=0d0

  ! Compute Bondi-Hoyle accretion rate
  !$omp parallel do schedule(static) private(isink,density,c2mean,velocity, &
  !$omp & volume,i,v2mean,alpha,ZZ1,ZZ2,r_lso,epsilon_r)
  do isink=1,nsink
     density=0d0
     c2mean=0d0
     velocity=0d0
     volume=0d0
     do i=levelmin,nlevelmax
        ! A globally empty level has no donor gas. Ignore both never-filled
        ! buffers and stale contributions left after derefinement.
        if(numbtot(1,i)==0)cycle
        density=density+weighted_density(isink,i)
        c2mean =c2mean +weighted_c2   (isink,i)
        velocity(1)=velocity(1)+weighted_momentum(isink,i,1)
        velocity(2)=velocity(2)+weighted_momentum(isink,i,2)
        velocity(3)=velocity(3)+weighted_momentum(isink,i,3)
        volume =volume +weighted_volume (isink,i)
     end do
     density=density/volume
     ! --------------------------
     ! If volume-weighted
     ! --------------------------
     !velocity(1:3)=velocity(1:3)/volume
     !c2mean =c2mean /volume
     ! --------------------------
     ! If mass-weighted
     ! --------------------------
     velocity(1:3)=velocity(1:3)/volume/density
     c2mean =c2mean /volume/density
     ! --------------------------
     v_avgptr(isink)=dsqrt(SUM((velocity(1:3)-vsink(isink,1:3))**2))
     v2mean =min(SUM((velocity(1:3)-vsink(isink,1:3))**2),sigmav2)
     total_volume(isink)=volume
     alpha=max((density/d_star)**boost_acc,1d0)
     if(Esave(isink)==0d0.and.agn_mechanical_pending(4,isink)==0d0)then
        dMBHoverdt(isink)=alpha * fourpi *density* (factG*msink(isink))**2 &
             & / (c2mean+v2mean)**1.5d0
     else
        ! Prevent the accretion of new material onto the BH if
        ! energy has not been released in the previous coarse time step
        dMBHoverdt(isink)=0d0
     endif
!!$     dMEdoverdt(isink)=fourpi*6.67d-8*msink(isink)*scale_m*1.66d-24/(0.1*6.652d-25*3d10) &
!!$     & /(scale_m/scale_t)
     if(spin_bh)then
        ZZ1=1d0+(1d0-spinmag(isink)**2)**onethird*((1d0+spinmag(isink))**onethird &
             & +(1d0-spinmag(isink))**onethird)
        ZZ2=SQRT(3d0*spinmag(isink)**2+ZZ1**2)
        if(spinmag(isink).ge.0d0)then
           r_lso=3d0+ZZ2-SQRT((3d0-ZZ1)*(3d0+ZZ1+2d0*ZZ2))
        else
           r_lso=3d0+ZZ2+SQRT((3d0-ZZ1)*(3d0+ZZ1+2d0*ZZ2))
        endif
        epsilon_r=1d0-sqrt(1d0-2d0/(3d0*r_lso))
     else
        epsilon_r=0.1d0
     endif
     dMEdoverdt(isink)=prefact*msink(isink)/epsilon_r
     if(dMBHoverdt(isink)/dMEdoverdt(isink) .lt. X_floor)dMBHoverdt(isink)=f_bondi*dMBHoverdt(isink)
     c_avgptr(isink)=dsqrt(c2mean)
     d_avgptr(isink)=density
  end do
  !$omp end parallel do

  ! Loop over cpus
  do icpu=1,ncpu
     if(numbl(icpu,ilevel).le.0) goto 102
     call pthreadLinkedList(headl(icpu,ilevel), numbl(icpu,ilevel), &
          nthreads, nparticles_omp, ptrhead_omp, next)
     !$omp parallel private(mythread,npart3,igrid,jgrid,npart1,npart2, &
     !$omp    ipart,jpart,next_part,ig,ip,ind_grid,ind_part,ind_grid_part)
        mythread = omp_get_thread_num()
        npart3 = nparticles_omp(mythread)
        igrid = ptrhead_omp(mythread)

        ig=0
        ip=0
        do jgrid=1,npart3
           npart1=numbp(igrid)  ! Number of particles in the grid
           npart2=0
           ! Count sink and cloud particles
           if(npart1>0)then
              ipart=headp(igrid)
              ! Loop over particles
              do jpart=1,npart1
                 ! Save next particle   <--- Very important !!!
                 next_part=nextp(ipart)
                 if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
                    npart2=npart2+1
                 endif
                 ipart=next_part  ! Go to next particle
              end do
           endif

           ! Gather sink and cloud particles
           if(npart2>0)then
              ig=ig+1
              ind_grid(ig)=igrid
              ipart=headp(igrid)
              ! Loop over particles
              do jpart=1,npart1
                 ! Save next particle   <--- Very important !!!
                 next_part=nextp(ipart)
                 ! Select only sink particles
                 if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
                    if(ig==0)then
                       ig=1
                       ind_grid(ig)=igrid
                    end if
                    ip=ip+1
                    ind_part(ip)=ipart
                    ind_grid_part(ip)=ig
                 endif
                 if(ip==nvector)then
                    call accrete_bondi(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel, &
                         & bondi_cell_locks,n_bondi_locks,sink_thread(:,:,mythread),nscalar, &
                         & scalar_fields(1:nscalar),metal_slot,capture_radiation,accretion_error(mythread),accretion_notice(:,mythread))
                    ip=0
                    ig=0
                 end if
                 ipart=next_part  ! Go to next particle
              end do
              ! End loop over particles
           end if

           igrid=next(igrid)   ! Go to next grid
        end do
        ! End loop over grids
        if(ip>0) then
           call accrete_bondi(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel, &
                & bondi_cell_locks,n_bondi_locks,sink_thread(:,:,mythread),nscalar, &
                         & scalar_fields(1:nscalar),metal_slot,capture_radiation,accretion_error(mythread),accretion_notice(:,mythread))
        endif
     !$omp end parallel
102  end do
  ! End loop over cpus
  deallocate(nparticles_omp, ptrhead_omp)

  receipt_error=maxval(accretion_error)
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(receipt_error,receipt_error_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
  receipt_error=receipt_error_all
#endif
  notice_sum=sum(accretion_notice,dim=2)
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(notice_sum,notice_all,2,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
  notice_sum=notice_all
#endif
  if(myid==1)then
     if(notice_sum(1)>0.and..not.notice_reported(1))write(*,*) &
          'AGN accretion skipped for finite invalid composition: ',notice_sum(1),' events; further notices suppressed'
     if(notice_sum(2)>0.and..not.notice_reported(2))write(*,*) &
          'AGN accretion used current donor density for zero initial reference: ',notice_sum(2), &
          ' events; further notices suppressed'
  endif
  notice_reported=notice_reported.or.notice_sum>0
  deallocate(accretion_error,accretion_notice)
  if(receipt_error/=0)then
     if(myid==1)write(*,*) 'Invalid accretion event rejected before donor mutation'
     call clean_stop
  endif

  ! Deterministic per-sink reduction of thread-private accretion ledgers.
  msink_new=0d0; vsink_new=0d0; dMBH_coarse_new=0d0; dMEd_coarse_new=0d0; dMsmbh_new=0d0
  !$omp parallel do schedule(static) private(isink,mythread)
  do isink=1,nsink
     do mythread=0,nthreads-1
        msink_new(isink)=msink_new(isink)+sink_thread(isink,1,mythread)
        vsink_new(isink,1:ndim)=vsink_new(isink,1:ndim) &
             & +sink_thread(isink,2:1+ndim,mythread)
        dMBH_coarse_new(isink)=dMBH_coarse_new(isink) &
             & +sink_thread(isink,2+ndim,mythread)
        dMEd_coarse_new(isink)=dMEd_coarse_new(isink) &
             & +sink_thread(isink,3+ndim,mythread)
        dMsmbh_new(isink)=dMsmbh_new(isink) &
             & +sink_thread(isink,4+ndim,mythread)
        radiated_new(isink)=radiated_new(isink)+sink_thread(isink,5+ndim,mythread)
        mechanical_new(:,isink)=mechanical_new(:,isink)+sink_thread(isink,6+ndim:8+ndim,mythread)
     end do
  end do
  !$omp end parallel do
  deallocate(sink_thread)

  if(nsink>0)then
#ifndef WITHOUTMPI
     ! Pack 8+ndim fields: legacy receipts plus EM, heat, jet erg and jet loading mass.
     npack = (8+ndim)*nsink
     allocate(sink_sbuf(1:npack), sink_rbuf(1:npack))
     ip_buf = 0
     sink_sbuf(ip_buf+1:ip_buf+nsink) = msink_new(1:nsink); ip_buf = ip_buf + nsink
     do idim=1,ndim
        sink_sbuf(ip_buf+1:ip_buf+nsink) = vsink_new(1:nsink,idim); ip_buf = ip_buf + nsink
     end do
     sink_sbuf(ip_buf+1:ip_buf+nsink) = dMBH_coarse_new(1:nsink); ip_buf = ip_buf + nsink
     sink_sbuf(ip_buf+1:ip_buf+nsink) = dMEd_coarse_new(1:nsink); ip_buf = ip_buf + nsink
     sink_sbuf(ip_buf+1:ip_buf+nsink) = dMsmbh_new(1:nsink);      ip_buf = ip_buf + nsink
     sink_sbuf(ip_buf+1:ip_buf+nsink) = radiated_new; ip_buf = ip_buf + nsink
     do channel=1,3
        sink_sbuf(ip_buf+1:ip_buf+nsink)=mechanical_new(channel,:); ip_buf=ip_buf+nsink
     enddo
     call MPI_ALLREDUCE(sink_sbuf, sink_rbuf, npack, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
     ip_buf = 0
     msink_all=0d0; vsink_all=0d0; dMBH_coarse_all=0d0; dMEd_coarse_all=0d0; dMsmbh_all=0d0
     msink_all(1:nsink) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
     do idim=1,ndim
        vsink_all(1:nsink,idim) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
     end do
     dMBH_coarse_all(1:nsink) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
     dMEd_coarse_all(1:nsink) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
     dMsmbh_all(1:nsink)      = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
     radiated_all = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf=ip_buf+nsink
     do channel=1,3
        mechanical_all(channel,:)=sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf=ip_buf+nsink
     enddo
     deallocate(sink_sbuf, sink_rbuf)
#else
     msink_all=msink_new
     vsink_all=vsink_new
     dMBH_coarse_all=dMBH_coarse_new
     dMEd_coarse_all=dMEd_coarse_new
     dMsmbh_all       =dMsmbh_new
     radiated_all=radiated_new
     mechanical_all=mechanical_new
#endif
  endif

  receipt_error=0
  if(.not.all(ieee_is_finite(radiated_all)).or.any(radiated_all<0d0))receipt_error=1
  if(.not.all(ieee_is_finite(agn_pending_erg(1:nsink)+radiated_all)))receipt_error=1
  if(.not.all(ieee_is_finite(mechanical_all)).or.any(mechanical_all<0d0))receipt_error=1
  if(.not.all(ieee_is_finite(agn_mechanical_pending(1:3,1:nsink)+mechanical_all)))receipt_error=1
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(receipt_error,receipt_error_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
  receipt_error=receipt_error_all
#endif
  if(receipt_error/=0)then
     if(myid==1)write(*,*) 'Invalid reduced AGN accepted energy'
     call clean_stop
  endif
  agn_pending_erg(1:nsink)=agn_pending_erg(1:nsink)+radiated_all
  agn_mechanical_pending(1:3,1:nsink)=agn_mechanical_pending(1:3,1:nsink)+mechanical_all
  deallocate(radiated_new,radiated_all,mechanical_new,mechanical_all)
  !$omp parallel do schedule(static) private(isink)
  do isink=1,nsink
     vsink(isink,1:ndim)=vsink(isink,1:ndim)*msink(isink)+vsink_all(isink,1:ndim)
     msink(isink)   =msink(isink)       +msink_all(isink)
     vsink(isink,1:ndim)=vsink(isink,1:ndim)/msink(isink)
     dMBH_coarse(isink)=dMBH_coarse(isink)+dMBH_coarse_all(isink)
     dMEd_coarse(isink)=dMEd_coarse(isink)+dMEd_coarse_all(isink)
     dMsmbh   (isink)=dMsmbh      (isink)+dMsmbh_all     (isink)
  end do
  !$omp end parallel do

  ! YDspin
  if(spin_bh)call kjhan_growspin
  ! YDspin

111 format('  +Entering grow_bondi for level ',I2)

end subroutine grow_bondi
!################################################################
!################################################################
!################################################################
!################################################################
subroutine accrete_bondi(ind_grid,ind_part,ind_grid_part,ng,np,ilevel, &
     & bondi_cell_locks,n_bondi_locks,sink_thread,nscalar,scalar_fields,metal_slot,capture_radiation,receipt_error,notice)
  use agn_feedback_deposition, only: agn_accretion_receipt, agn_accrete_scalars, agn_eddington_ratio, agn_partition_release
  use snrt_agn_efficiency, only: snrt_agn_reference_active
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use amr_commons
  use pm_commons
  use hydro_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH, twopi
  use omp_lib, ONLY: omp_lock_kind, omp_set_lock, omp_unset_lock
#include "amr_index.h"
  implicit none
  integer::ng,np,ilevel,n_bondi_locks
  integer,intent(in)::nscalar,scalar_fields(nscalar),metal_slot
  integer,intent(inout)::receipt_error,notice(2)
  logical,intent(in)::capture_radiation
  integer::cell_ierr
  real(dp)::donor_row(nvar),donor_before(nvar),gross_mass,radiated_erg
  character(len=8)::rar_receipt_env
  integer::rar_receipt_status
  logical::rar_receipt_enabled
  real(dp)::event_radiated(nvector),event_mechanical(3,nvector),partitioned(4)
  logical::reference_model
  integer,dimension(1:nvector)::ind_grid
  integer,dimension(1:nvector)::ind_grid_part,ind_part
  integer(omp_lock_kind),dimension(1:n_bondi_locks),intent(inout)::bondi_cell_locks
  real(dp),dimension(1:max(nsink,1),1:8+ndim),intent(inout)::sink_thread
  !-----------------------------------------------------------------------
  ! This routine is called by subroutine bondi_hoyle.
  !-----------------------------------------------------------------------
  integer::i,j,idim,nx_loc,isink,ilock
  integer(i8b)::ksink
  real(dp)::xxx,mmm,r2,v2,c2,d,u,v,w,e,bx1,bx2,by1,by2,bz1,bz2,z
  real(dp)::dx,dx_loc,scale,vol_loc,weight,acc_mass,temp
  logical::error
  ! Grid based arrays
  real(dp),dimension(1:nvector,1:ndim)::x0
  integer ,dimension(1:nvector)::ind_cell
  integer ,dimension(1:nvector,1:threetondim)::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim)::nbors_father_grids
  ! Particle based arrays
  integer,dimension(1:nvector)::igrid_son,ind_son
  integer,dimension(1:nvector)::list1
  logical,dimension(1:nvector)::ok
  real(dp),dimension(1:nvector)::meff
  real(dp),dimension(1:nvector,1:ndim)::x
  integer ,dimension(1:nvector,1:ndim)::id,igd,icd
  integer ,dimension(1:nvector)::igrid,icell,indp,kg
  real(dp),dimension(1:3)::skip_loc
  real(dp)::floorB,d_ini,dmsink,X_radio,density,volume
  real(dp)::E_acc,d_x,d_y,d_z,uacc,vacc,wacc,ekin,dx_min,vol_min,rmax
  real(dp)::xx,yy,zz,rr,ddebris,drcyl,fekAGN,E_centre,psy,dx_temp
  integer ::ncloud,ii,jj,kk
  real(dp)::E_sp,j_sp,uc,vc,wc,r_close,dr,j_x,j_y,j_z,jtot,dzjet,drjet
  real(dp)::dmom,ekk,dvdrag,vnorm_rel,factor,mach,alpha,cgas,fudge,factG
  real(dp),dimension(1:ndim)::dpdrag,vrel,fdrag
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,pi,d_star
  real(dp)::epsilon_r
  logical,dimension(1:nvector)::event_ok
  integer,dimension(1:nvector)::event_sink
  real(dp),dimension(1:nvector)::event_mp,event_dmbh,event_dmed,event_dmsmbh
  real(dp),dimension(1:nvector,1:ndim)::event_vp,event_momentum
  real(dp)::dmsink_net,mp_old

  rar_receipt_env=''
  call get_environment_variable('RAR_SINK_ACCRETION_LEDGER',rar_receipt_env,status=rar_receipt_status)
  rar_receipt_enabled=rar_receipt_status==0.and.trim(rar_receipt_env)=='1'

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  pi=twopi/2d0
  factG=1d0
  if(cosmo)factG=3d0/8d0/pi*omega_m*aexp
  fudge=2d0*twopi*factG**2
  d_star=1d100
  if (star)then
     d_star=n_star/scale_nH
  else
     d_star=5d1/scale_nH
  endif

  ! Floor to avoid empty cells
  floorB=0.75d0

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
  dx_min=scale*0.5d0**nlevelmax/aexp
  rmax=2.0d0*dx_min

  xx=0.0; yy=0.0;zz=0.0
  ncloud=0
#if NDIM==3
  do kk=-8,8
     zz=dble(kk)*dx_min/2.0
#endif
#if NDIM>1
     do jj=-8,8
   yy=dble(jj)*dx_min/2.0
#endif
   do ii=-8,8
      xx=dble(ii)*dx_min/2.0
      rr=sqrt(xx*xx+yy*yy+zz*zz)
      if(rr<=rmax)ncloud=ncloud+1
   end do
#if NDIM>1
     end do
#endif
#if NDIM==3
  end do
#endif

 ! Lower left corner of 3x3x3 grid-cube
  do idim=1,ndim
     do i=1,ng
        x0(i,idim)=xg(ind_grid(i),idim)-3.0D0*dx
     end do
  end do

  ! Gather 27 neighboring father cells (should be present anytime !)
  do i=1,ng
     ind_cell(i)=father(ind_grid(i))
  end do
  call get3cubefather(ind_cell,nbors_father_cells,nbors_father_grids,ng,ilevel)

  ! Rescale position at level ilevel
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

  ! Check for illegal moves
  error=.false.
  do idim=1,ndim
     do j=1,np
        if(x(j,idim)<=0.0D0.or.x(j,idim)>=6.0D0)error=.true.
     end do
  end do
  if(error)then
     write(*,*)'problem in accrete_bondi'
     write(*,*)ilevel,ng,np
     stop
  end if

  ! NGP at level ilevel
  do idim=1,ndim
     do j=1,np
        id(j,idim)=x(j,idim)
     end do
  end do

   ! Compute parent grids
  do idim=1,ndim
     do j=1,np
        igd(j,idim)=id(j,idim)/2
     end do
  end do
#if NDIM==1
  do j=1,np
     kg(j)=1+igd(j,1)
  end do
#endif
#if NDIM==2
  do j=1,np
     kg(j)=1+igd(j,1)+3*igd(j,2)
  end do
#endif
#if NDIM==3
  do j=1,np
     kg(j)=1+igd(j,1)+3*igd(j,2)+9*igd(j,3)
  end do
#endif
  do j=1,np
     igrid(j)=son(nbors_father_cells(ind_grid_part(j),kg(j)))
  end do

  ! Check if particles are entirely in level ilevel
  ok(1:np)=.true.
  do j=1,np
     ok(j)=ok(j).and.igrid(j)>0
  end do

  ! Compute parent cell position
  do idim=1,ndim
     do j=1,np
        if(ok(j))then
           icd(j,idim)=id(j,idim)-2*igd(j,idim)
        end if
     end do
  end do
#if NDIM==1
  do j=1,np
     if(ok(j))then
        icell(j)=1+icd(j,1)
     end if
  end do
#endif
#if NDIM==2
  do j=1,np
     if(ok(j))then
        icell(j)=1+icd(j,1)+2*icd(j,2)
     end if
  end do
#endif
#if NDIM==3
  do j=1,np
     if(ok(j))then
        icell(j)=1+icd(j,1)+2*icd(j,2)+4*icd(j,3)
     end if
  end do
#endif

  ! Compute parent cell adress
  do j=1,np
     if(ok(j))then
        indp(j)=ICELL_OF(igrid(j),icell(j))
     end if
  end do

  ! Build one event record per cloud particle.  The coupled hydro state
  ! update remains atomic at cell granularity, while unrelated cells can
  ! proceed concurrently.  Particle and sink updates are deferred until
  ! after the cell lock is released.
  event_radiated=0d0; event_mechanical=0d0
  reference_model=snrt_agn_reference_active()
  event_ok(1:np)=.false.
  event_mp(1:np)=0d0
  event_vp(1:np,1:ndim)=0d0
  event_momentum(1:np,1:ndim)=0d0
  event_dmbh(1:np)=0d0
  event_dmed(1:np)=0d0
  event_dmsmbh(1:np)=0d0
  do j=1,np
     if(ok(j))then
        ksink=-idp(ind_part(j))
        event_sink(j)=ksink
        r2=0d0
        do idim=1,ndim
           r2=r2+(xp(ind_part(j),idim)-xsink(ksink,idim))**2
        end do
        if(.not.all(ieee_is_finite([r2k(ksink),total_volume(ksink), &
             dMBHoverdt(ksink),dMEdoverdt(ksink),dtnew(ilevel)])))then
           if(receipt_error==0)write(*,*)'Bondi invalid inputs rank/sink/r2k/volume/rates/dt:', &
                myid,ksink,r2k(ksink),total_volume(ksink),dMBHoverdt(ksink),dMEdoverdt(ksink),dtnew(ilevel)
           receipt_error=1
           cycle
        endif
        if(min(dMBHoverdt(ksink),dMEdoverdt(ksink))<0d0.or.dtnew(ilevel)<0d0)then
           receipt_error=1
           cycle
        endif
        if(r2k(ksink)<=0d0.or.total_volume(ksink)<=0d0)then
           if(receipt_error==0)write(*,*)'Bondi invalid support rank/sink/r2k/volume:', &
                myid,ksink,r2k(ksink),total_volume(ksink)
           receipt_error=1
           cycle
        endif
        weight=exp(-r2/r2k(ksink))

        ! A striped lock is sufficient: collisions merely serialize two
        ! unrelated cells, whereas equal cell indices always share a lock.
        ilock=1+mod(indp(j)-1,n_bondi_locks)
        call omp_set_lock(bondi_cell_locks(ilock))

        donor_row=uold(indp(j),1:nvar)
        if(rar_receipt_enabled)donor_before=donor_row
        if(.not.all(ieee_is_finite(donor_row(1:ndim+2))).or.donor_row(1)<=0d0)then
           if(receipt_error==0)write(*,*)'Bondi invalid donor rank/cell/hydro:',myid,indp(j),donor_row(1:ndim+2)
           receipt_error=1
           call omp_unset_lock(bondi_cell_locks(ilock))
           cycle
        endif
        d=uold(indp(j),1)
        u=uold(indp(j),2)/d
#if NDIM>1
        v=uold(indp(j),3)/d
#endif
#if NDIM>2
        w=uold(indp(j),4)/d
#endif
        e=uold(indp(j),ndim+2)/d

#ifdef SOLVERmhd
        bx1=uold(indp(j),6)
        by1=uold(indp(j),7)
        bz1=uold(indp(j),8)
        bx2=uold(indp(j),nvar+1)
        by2=uold(indp(j),nvar+2)
        bz2=uold(indp(j),nvar+3)
        e=e-0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)/d
#endif
        d_ini=unew(indp(j),1)
        acc_mass=min(dMBHoverdt(ksink),dMEdoverdt(ksink)) &
             & *weight/total_volume(ksink)*dtnew(ilevel)
        if(spin_bh)then
           epsilon_r=eps_sink(ksink)
        else
           epsilon_r=0.1d0
        endif
        if(mad_jet)then
           if(agn_eddington_ratio(dMBHoverdt(ksink),dMEdoverdt(ksink)).lt.X_floor)then
              ! from Benson & Babul 2009, for an ADAF
              epsilon_r=epsilon_r*agn_eddington_ratio(dMBHoverdt(ksink),dMEdoverdt(ksink))/X_floor
           endif
        endif
        call agn_accretion_receipt(d,d_ini,vol_loc,acc_mass,floorB,epsilon_r, &
             scale_d*scale_l**3,gross_mass,dmsink_net,radiated_erg,cell_ierr)
        if(cell_ierr==0)then
           if(d_ini==0d0)notice(2)=notice(2)+1
           call agn_accrete_scalars(donor_row,scalar_fields,metal_slot,gross_mass,vol_loc,cell_ierr,ndim+2)
        endif
        if(cell_ierr/=0)then
           if(cell_ierr==2)then
              notice(1)=notice(1)+1
           else
              if(receipt_error==0)write(*,*)'Bondi invalid receipt rank/cell/status/rho/rho0/volume/request:', &
                   myid,indp(j),cell_ierr,d,d_ini,vol_loc,acc_mass
              receipt_error=1
           endif
           call omp_unset_lock(bondi_cell_locks(ilock))
           cycle
        endif
        if(reference_model)then
           call agn_partition_release(radiated_erg,dmsink_net, &
                agn_eddington_ratio(dMBHoverdt(ksink),dMEdoverdt(ksink)),X_floor,partitioned,cell_ierr)
           if(cell_ierr/=0)then
              receipt_error=1
              call omp_unset_lock(bondi_cell_locks(ilock))
              cycle
           endif
           event_radiated(j)=partitioned(1)
           event_mechanical(:,j)=partitioned(2:4)
        else if(capture_radiation)then
           event_radiated(j)=radiated_erg
        endif

        ! Save the sink ledger contribution in this event.  It is reduced
        ! into a thread-private sink array after the hydro transaction.
        event_dmbh(j)=dMBHoverdt(ksink)*weight/total_volume(ksink)*dtnew(ilevel)
        event_dmed(j)=dMEdoverdt(ksink)*weight/total_volume(ksink)*dtnew(ilevel)
        event_dmsmbh(j)=dmsink_net
        event_momentum(j,1)=dmsink_net*u
#if NDIM>1
        event_momentum(j,2)=dmsink_net*v
#endif
#if NDIM>2
        event_momentum(j,3)=dmsink_net*w
#endif

        mp_old=mp(ind_part(j))
        event_mp(j)=mp_old+dmsink_net
        event_vp(j,1)=(mp_old*vp(ind_part(j),1)+dmsink_net*u)/event_mp(j)
#if NDIM>1
        event_vp(j,2)=(mp_old*vp(ind_part(j),2)+dmsink_net*v)/event_mp(j)
#endif
#if NDIM>2
        event_vp(j,3)=(mp_old*vp(ind_part(j),3)+dmsink_net*w)/event_mp(j)
#endif

        dmsink=gross_mass
        d=d-gross_mass/vol_loc
#ifdef SOLVERmhd
        e=e+0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)/d
#endif
        uold(indp(j),1)=d
        uold(indp(j),2)=d*u
#if NDIM>1
        uold(indp(j),3)=d*v
#endif
#if NDIM>2
        uold(indp(j),4)=d*w
#endif
        uold(indp(j),ndim+2)=d*e
        uold(indp(j),scalar_fields)=donor_row(scalar_fields)


        if(drag)then
           d=uold(indp(j),1)
           u=uold(indp(j),2)/d
           v=uold(indp(j),3)/d
           w=uold(indp(j),4)/d
           ekk=0.5d0*d*(u*u+v*v+w*w)
           e=uold(indp(j),ndim+2)-ekk
#ifdef SOLVERmhd
           e=e-0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)
#endif
           cgas=sqrt(gamma*(gamma-1d0)*e/d)
           ! Compute the drag force exerted by the gas on the sink particle
           vrel(1)=event_vp(j,1)-u
           vrel(2)=event_vp(j,2)-v
           vrel(3)=event_vp(j,3)-w
           vnorm_rel=sqrt( vrel(1)**2 + vrel(2)**2 + vrel(3)**2 )
           mach=vnorm_rel/cgas
           alpha=max((d/d_star)**boost_drag,1d0)
           factor=alpha * fudge * d*msink(ksink)/cgas**2 / vnorm_rel
           if(mach.le.0.950d0)factor=factor/mach**2*(0.5d0*log((1d0+mach)/(1d0-mach))-mach)
           if(mach.ge.1.007d0)factor=factor/mach**2*(0.5d0*log(mach**2-1d0)+3.2d0)
           factor=MIN(factor,1d0/dtnew(ilevel))
           do idim=1,ndim
              fdrag(idim)= - factor * vrel(idim)
           enddo
           do idim=1,ndim
              dvdrag=fdrag(idim)*dtnew(ilevel)
              dpdrag(idim)=event_mp(j)*dvdrag
              event_vp(j,idim)=event_vp(j,idim)+dvdrag
              event_momentum(j,idim)=event_momentum(j,idim)+dpdrag(idim)
           enddo

           ekk=0.0d0
           do idim=1,ndim
              dmom=dpdrag(idim)/vol_loc
              uold(indp(j),idim+1)=uold(indp(j),idim+1)-dmom
              ekk=ekk+0.5d0*uold(indp(j),idim+1)**2/d
           enddo
           ! Update the total energy with new corresponding kinetic energy
           e=e+ekk
#ifdef SOLVERmhd
           e=e+0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)
#endif
           uold(indp(j),ndim+2)=e

        endif
        event_ok(j)=.true.
        if(rar_receipt_enabled)then
!$omp critical(rar_sink_receipt)
           write(*,'(A,1X,5(I0,1X),*(ES25.16E3,1X))') 'RAR_NATIVE_SINK_ACCRETION_V1', &
                nstep_coarse,ilevel,indp(j),idsink(ksink),nvar,t,vol_loc,gross_mass,dmsink_net, &
                epsilon_r,radiated_erg,donor_before,uold(indp(j),1:nvar),event_momentum(j,:)
!$omp end critical(rar_sink_receipt)
        endif
        call omp_unset_lock(bondi_cell_locks(ilock))
     endif

  end do

  ! The cloud particles are unique entries in the linked lists, and this
  ! sink ledger belongs to the calling thread.  No atomics are required.
  do j=1,np
     if(event_ok(j))then
        ksink=event_sink(j)
        mp(ind_part(j))=event_mp(j)
        vp(ind_part(j),1:ndim)=event_vp(j,1:ndim)
        sink_thread(ksink,1)=sink_thread(ksink,1)+event_dmsmbh(j)
        sink_thread(ksink,2:1+ndim)=sink_thread(ksink,2:1+ndim) &
             & +event_momentum(j,1:ndim)
        sink_thread(ksink,2+ndim)=sink_thread(ksink,2+ndim)+event_dmbh(j)
        sink_thread(ksink,3+ndim)=sink_thread(ksink,3+ndim)+event_dmed(j)
        sink_thread(ksink,4+ndim)=sink_thread(ksink,4+ndim)+event_dmsmbh(j)
        sink_thread(ksink,5+ndim)=sink_thread(ksink,5+ndim)+event_radiated(j)
        sink_thread(ksink,6+ndim:8+ndim)=sink_thread(ksink,6+ndim:8+ndim)+event_mechanical(:,j)
     endif
  end do

end subroutine accrete_bondi
!################################################################
!################################################################
!################################################################
!################################################################
subroutine grow_jeans(ilevel)
  use pm_commons
  use amr_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  integer::ilevel
  !------------------------------------------------------------------------
  ! This routine determines if a cell covered by an old sink particle
  ! cross the density threshold for sink particle formation.If so, the
  ! density is reduced and the corresponding mass is given to the sink.
  ! On exit, sink mass and velocity are modified.
  !------------------------------------------------------------------------
  integer::igrid,jgrid,ipart,jpart,next_part,idim,info
  integer::i,ig,ip,npart1,npart2,icpu,nx_loc,isink
  integer::npack,ip_buf
  real(dp),allocatable,dimension(:)::sink_sbuf,sink_rbuf
#ifndef _OPENMP
  integer,dimension(1:nvector),save::ind_grid,ind_part,ind_grid_part
#else
  integer,target, allocatable::Pind_grid(:,:),Pind_part(:,:),Pind_grid_part(:,:)
  integer,pointer::ind_grid(:),ind_part(:),ind_grid_part(:)
  common /omp_g_j/ ind_grid, ind_part, ind_grid_part
!$omp threadprivate(/omp_g_j/)
#endif
  real(dp)::r2,density,volume
  integer::nlevelmax_loc
  real(dp)::dx_min,vol_min,dx,dx_temp
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,scale
  real(dp)::d0,mstar,nISM,nCOM
#ifdef _OPENMP
  integer, dimension(:), allocatable:: nparticles, ptrhead
  integer:: nthreads,mythread,npart3
  common /omp1_threads/ mythread
!$omp threadprivate(/omp1_threads/)
#endif

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel
#ifdef _OPENMP
!$omp parallel shared(nthreads)
  mythread = omp_get_thread_num()
  if(mythread.eq.0) nthreads = omp_get_num_threads()
!$omp end parallel
  allocate(nparticles(0:nthreads-1), ptrhead(0:nthreads-1))
  allocate(Pind_grid(1:nvector,0:nthreads-1))
  allocate(Pind_part(1:nvector,0:nthreads-1))
  allocate(Pind_grid_part(1:nvector,0:nthreads-1))
!$omp parallel
  ind_grid=>Pind_grid(:,mythread)
  ind_part=>Pind_part(:,mythread)
  ind_grid_part=>Pind_grid_part(:,mythread)
!$omp end parallel
#endif

  nx_loc=(icoarse_max-icoarse_min+1)
  scale=boxlen/dble(nx_loc)

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

  ! Reset new sink variables
  msink_new=0d0; vsink_new=0d0

  ! Finest cell size
  dx_min=(0.5D0**nlevelmax)*scale
  vol_min=dx_min**ndim
  ! Typical ISM mass density from H/cc to code units
  nISM = n_star
  nCOM = del_star*omega_b*rhoc/aexp**3*XH/mH
  nISM = MAX(nCOM,nISM)
  d0   = nISM/scale_nH
  ! Star particle mass
  mstar=MAX(del_star*omega_b*rhoc*XH/mH,n_star)/(scale_nH*aexp**3)*vol_min
  do i=1,nlevelmax
     dx_temp=scale*0.5D0**i
     ! Test is designed so that nlevelmax is activated at aexp \simeq 0.8
     if(d0*(dx_temp/2.0)**ndim.ge.mstar/2d0)nlevelmax_loc=i+1
  enddo

  ! Ensure that sinks accrete according to jeans only from the most refined cells
  if(ilevel .lt. nlevelmax_loc) then
  deallocate(nparticles,ptrhead)
  return
  endif

  ! Loop over cpus
  do icpu=1,ncpu
     if(numbl(icpu,ilevel).le.0) goto 102
     igrid=headl(icpu,ilevel)
#ifdef _OPENMP
     call pthreadLinkedList(headl(icpu,ilevel), numbl(icpu,ilevel), nthreads, nparticles, ptrhead, next)
!$omp parallel private(npart3,igrid,jgrid,npart1,npart2,ipart,next_part,ip,ig)
     ig=0
     ip=0
     npart3 = nparticles(mythread)
     igrid = ptrhead(mythread)
     do jgrid=1,npart3
#else
     ig=0
     ip=0
     ! Loop over grids
     do jgrid=1,numbl(icpu,ilevel)
#endif
   npart1=numbp(igrid)  ! Number of particles in the grid
   npart2=0

   ! Count sink and cloud particles
   if(npart1>0)then
      ipart=headp(igrid)
      ! Loop over particles
      do jpart=1,npart1
         ! Save next particle   <--- Very important !!!
         next_part=nextp(ipart)
         if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
       npart2=npart2+1
         endif
         ipart=next_part  ! Go to next particle
      end do
   endif

   ! Gather sink and cloud particles
   if(npart2>0)then
      ig=ig+1
      ind_grid(ig)=igrid
      ipart=headp(igrid)
      ! Loop over particles
      do jpart=1,npart1
         ! Save next particle   <--- Very important !!!
         next_part=nextp(ipart)
         ! Select only sink particles
         if(ptypep(ipart)==PTYPE_SINK .and. idp(ipart).ge.-nsinkmax)then
       if(ig==0)then
          ig=1
          ind_grid(ig)=igrid
       end if
       ip=ip+1
       ind_part(ip)=ipart
       ind_grid_part(ip)=ig
         endif
         if(ip==nvector)then
       call kjhan_accrete_jeans(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
       ip=0
       ig=0
         end if
         ipart=next_part  ! Go to next particle
      end do
      ! End loop over particles
   end if

   igrid=next(igrid)   ! Go to next grid
     end do

     ! End loop over grids
     if(ip>0) then
     call kjhan_accrete_jeans(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
     endif
!$omp end parallel
102  end do
  ! End loop over cpus

  if(nsink>0)then
#ifndef WITHOUTMPI
     ! Pack 4 fields: msink(1)+vsink(3)
     npack = (1+ndim)*nsink
     allocate(sink_sbuf(1:npack), sink_rbuf(1:npack))
     ip_buf = 0
     sink_sbuf(ip_buf+1:ip_buf+nsink) = msink_new(1:nsink); ip_buf = ip_buf + nsink
     do idim=1,ndim
        sink_sbuf(ip_buf+1:ip_buf+nsink) = vsink_new(1:nsink,idim); ip_buf = ip_buf + nsink
     end do
     call MPI_ALLREDUCE(sink_sbuf, sink_rbuf, npack, MPI_DOUBLE_PRECISION, MPI_SUM, MPI_COMM_WORLD, info)
     ip_buf = 0
     msink_all=0d0; vsink_all=0d0
     msink_all(1:nsink) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
     do idim=1,ndim
        vsink_all(1:nsink,idim) = sink_rbuf(ip_buf+1:ip_buf+nsink); ip_buf = ip_buf + nsink
     end do
     deallocate(sink_sbuf, sink_rbuf)
#else
     msink_all=msink_new
     vsink_all=vsink_new
#endif
  endif
  do isink=1,nsink
     vsink(isink,1:ndim)=vsink(isink,1:ndim)*msink(isink)+vsink_all(isink,1:ndim)
     msink(isink)   =msink(isink)       +msink_all(isink)
     vsink(isink,1:ndim)=vsink(isink,1:ndim)/msink(isink)
  end do

111 format('  +Entering grow_jeans for level ',I2)
#ifdef _OPENMP
  deallocate(nparticles, ptrhead)
  deallocate(Pind_grid, Pind_grid_part, Pind_part)
#endif

end subroutine grow_jeans
!################################################################
!################################################################
!################################################################
!################################################################
subroutine kjhan_accrete_jeans(ind_grid,ind_part,ind_grid_part,ng,np,ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH, twopi
#include "amr_index.h"
  implicit none
  integer::ng,np,ilevel
  integer,dimension(1:nvector)::ind_grid
  integer,dimension(1:nvector)::ind_grid_part,ind_part
  !-----------------------------------------------------------------------
  ! This routine is called by subroutine bondi_hoyle.
  !-----------------------------------------------------------------------
  integer::i,j,idim,nx_loc,isink
  integer(i8b)::ksink
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,scale_m
  real(dp)::xxx,mmm,r2,v2,c2,d,u,v=0d0,w=0d0,e,bx1,bx2,by1,by2,bz1,bz2,z,oxy,iron
  real(dp)::dx,dx_loc,scale,vol_loc,temp,d_jeans,acc_mass,dd_sink,d_thres,nCOM
  real(dp)::factG,pi
  logical::error
#ifndef _OPENMP
  ! Grid based arrays
  real(dp),dimension(1:nvector,1:ndim),save::x0
  integer ,dimension(1:nvector),save::ind_cell
  integer ,dimension(1:nvector,1:threetondim),save::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim),save::nbors_father_grids
  ! Particle based arrays
  integer,dimension(1:nvector),save::igrid_son,ind_son
  integer,dimension(1:nvector),save::list1
  logical,dimension(1:nvector),save::ok
  real(dp),dimension(1:nvector,1:ndim),save::x
  integer ,dimension(1:nvector,1:ndim),save::id,igd,icd
  integer ,dimension(1:nvector),save::igrid,icell,indp,kg
#else
  ! Grid based arrays
  real(dp),dimension(1:nvector,1:ndim)::x0
  integer ,dimension(1:nvector)::ind_cell
  integer ,dimension(1:nvector,1:threetondim)::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim)::nbors_father_grids
  ! Particle based arrays
  integer,dimension(1:nvector)::igrid_son,ind_son
  integer,dimension(1:nvector)::list1
  logical,dimension(1:nvector)::ok
  real(dp),dimension(1:nvector,1:ndim)::x
  integer ,dimension(1:nvector,1:ndim)::id,igd,icd
  integer ,dimension(1:nvector)::igrid,icell,indp,kg
#endif
  real(dp),dimension(1:3)::skip_loc

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3d0

  pi=twopi/2d0
  factG=1
  if(cosmo)factG=3d0/8d0/pi*omega_m*aexp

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

  ! Density threshold for sink particle formation
  dd_sink=n_sink/scale_nH

#if NDIM==3
  ! Lower left corner of 3x3x3 grid-cube
  do idim=1,ndim
     do i=1,ng
   x0(i,idim)=xg(ind_grid(i),idim)-3.0D0*dx
     end do
  end do

  ! Gather 27 neighboring father cells (should be present anytime !)
  do i=1,ng
     ind_cell(i)=father(ind_grid(i))
  end do
  call get3cubefather(ind_cell,nbors_father_cells,nbors_father_grids,ng,ilevel)

  ! Rescale position at level ilevel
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

  ! Check for illegal moves
  error=.false.
  do idim=1,ndim
     do j=1,np
   if(x(j,idim)<=0.0D0.or.x(j,idim)>=6.0D0)error=.true.
     end do
  end do
  if(error)then
     write(*,*)'problem in kjhan_accrete_jeans'
     write(*,*)ilevel,ng,np
     stop
  end if

  ! NGP at level ilevel
  do idim=1,ndim
     do j=1,np
   id(j,idim)=x(j,idim)
     end do
  end do

   ! Compute parent grids
  do idim=1,ndim
     do j=1,np
   igd(j,idim)=id(j,idim)/2
     end do
  end do
#if NDIM==1
  do j=1,np
     kg(j)=1+igd(j,1)
  end do
#endif
#if NDIM==2
  do j=1,np
     kg(j)=1+igd(j,1)+3*igd(j,2)
  end do
#endif
#if NDIM==3
  do j=1,np
     kg(j)=1+igd(j,1)+3*igd(j,2)+9*igd(j,3)
  end do
#endif
  do j=1,np
     igrid(j)=son(nbors_father_cells(ind_grid_part(j),kg(j)))
  end do

  ! Check if particles are entirely in level ilevel
  ok(1:np)=.true.
  do j=1,np
     ok(j)=ok(j).and.igrid(j)>0
  end do

  ! Compute parent cell position
  do idim=1,ndim
     do j=1,np
   if(ok(j))then
      icd(j,idim)=id(j,idim)-2*igd(j,idim)
   end if
     end do
  end do
#if NDIM==1
  do j=1,np
     if(ok(j))then
   icell(j)=1+icd(j,1)
     end if
  end do
#endif
#if NDIM==2
  do j=1,np
     if(ok(j))then
   icell(j)=1+icd(j,1)+2*icd(j,2)
     end if
  end do
#endif
#if NDIM==3
  do j=1,np
     if(ok(j))then
   icell(j)=1+icd(j,1)+2*icd(j,2)+4*icd(j,3)
     end if
  end do
#endif

  ! Compute parent cell adress
  do j=1,np
     if(ok(j))then
   indp(j)=ICELL_OF(igrid(j),icell(j))
     end if
  end do

  ! Gather hydro variables
!$omp critical
  do j=1,np
     if(ok(j))then

   ! Convert to primitive variables
   d=uold(indp(j),1)
   u=uold(indp(j),2)/d
#if NDIM>1
   v=uold(indp(j),3)/d
#endif
#if NDIM>2
   w=uold(indp(j),4)/d
#endif
   e=uold(indp(j),ndim+2)/d
   if(metal)then
      z=uold(indp(j),imetal)/d
   endif
#ifdef SOLVERmhd
   bx1=uold(indp(j),6)
   by1=uold(indp(j),7)
   bz1=uold(indp(j),8)
   bx2=uold(indp(j),nvar+1)
   by2=uold(indp(j),nvar+2)
   bz2=uold(indp(j),nvar+3)
   e=e-0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)/d
#endif
   v2=(u**2+v**2+w**2)
   e=e-0.5d0*v2

   ! Jeans length related density threshold
   temp=max(e*(gamma-1.0),smallc**2)
   d_jeans=temp*pi/(4.0d0*dx_loc)**2/factG
   d_thres=d_jeans

   ! User defined density threshold
   !d_thres=dd_sink

   if(d .ge. d_thres)then
      ksink=-idp(ind_part(j))
      acc_mass=min((d-d_thres/4.0)*vol_loc,1d5*2d33/scale_m)
      !write(*,*)'Masse accretee par accretion de Jeans=',acc_mass*scale_m/2d33,' Msun'
      msink_new(ksink  )=msink_new(ksink  )+acc_mass
      vsink_new(ksink,1)=vsink_new(ksink,1)+acc_mass*u
#if NDIM>1
      vsink_new(ksink,2)=vsink_new(ksink,2)+acc_mass*v
#endif
#if NDIM>2
      vsink_new(ksink,3)=vsink_new(ksink,3)+acc_mass*w
#endif
      !d=d_thres/4.0
      d=d-acc_mass/vol_loc

      mp(ind_part(j))=mp(ind_part(j))+acc_mass

      ! Convert back to conservative variable
#ifdef SOLVERmhd
      e=e+0.125d0*((bx1+bx2)**2+(by1+by2)**2+(bz1+bz2)**2)/d
#endif
      e=e+0.5d0*(u**2+v**2+w**2)
      uold(indp(j),1)=d
      uold(indp(j),2)=d*u
#if NDIM>1
      uold(indp(j),3)=d*v
#endif
#if NDIM>2
      uold(indp(j),4)=d*w
#endif
      uold(indp(j),ndim+2)=d*e
      if(metal)then
         uold(indp(j),imetal)=d*z
      endif
   endif

     endif
  end do
!$omp end critical

#endif

end subroutine kjhan_accrete_jeans
!################################################################
!################################################################
!################################################################
!################################################################
subroutine kjhan_jet_AGN(ind_grid,ind_part,ind_grid_part,ng,np,ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
#include "amr_index.h"
  implicit none
  integer::ng,np,ilevel
  integer,dimension(1:nvector)::ind_grid
  integer,dimension(1:nvector)::ind_grid_part,ind_part
  !-----------------------------------------------------------------------
  ! This routine computes the angular momentum vector of the gas around
  ! the sink
  !-----------------------------------------------------------------------
  integer::i,j,idim,nx_loc,isink
  integer(i8b)::ksink
  real(dp)::xxx,mmm,r2,v2,c2,d,u,v,w,e,bx1,bx2,by1,by2,bz1,bz2,z
  real(dp)::dx,dx_loc,scale,vol_loc,weight,acc_mass,temp
  logical::error
  ! Grid based arrays
  real(dp),dimension(1:nvector,1:ndim)::x0
  integer ,dimension(1:nvector)::ind_cell
  integer ,dimension(1:nvector,1:threetondim)::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim)::nbors_father_grids
  ! Particle based arrays
  integer,dimension(1:nvector)::igrid_son,ind_son
  integer,dimension(1:nvector)::list1
  logical,dimension(1:nvector)::ok
  real(dp),dimension(1:nvector)::meff
  real(dp),dimension(1:nvector,1:ndim)::x
  integer ,dimension(1:nvector,1:ndim)::id,igd,icd
  integer ,dimension(1:nvector)::igrid,icell,indp,kg
  real(dp),dimension(1:3)::skip_loc
  real(dp)::d_x,d_y,d_z,uacc,vacc,wacc,ekin,dx_min,vol_min,rmax
  real(dp)::uc,vc,wc,r_close,dr,j_sp,E_sp
  integer ::ii,jj,kk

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

 ! Lower left corner of 3x3x3 grid-cube
  do idim=1,ndim
     do i=1,ng
        x0(i,idim)=xg(ind_grid(i),idim)-3.0D0*dx
     end do
  end do

  ! Gather 27 neighboring father cells (should be present anytime !)
  do i=1,ng
     ind_cell(i)=father(ind_grid(i))
  end do
  call get3cubefather(ind_cell,nbors_father_cells,nbors_father_grids,ng,ilevel)

  ! Rescale position at level ilevel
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

  ! Check for illegal moves
  error=.false.
  do idim=1,ndim
     do j=1,np
        if(x(j,idim)<=0.0D0.or.x(j,idim)>=6.0D0)error=.true.
     end do
  end do
  if(error)then
     write(*,*)'problem in kjhan_jet_AGN'
     write(*,*)ilevel,ng,np
     stop
  end if

  ! NGP at level ilevel
  do idim=1,ndim
     do j=1,np
        id(j,idim)=x(j,idim)
     end do
  end do

   ! Compute parent grids
  do idim=1,ndim
     do j=1,np
        igd(j,idim)=id(j,idim)/2
     end do
  end do
#if NDIM==1
  do j=1,np
     kg(j)=1+igd(j,1)
  end do
#endif
#if NDIM==2
  do j=1,np
     kg(j)=1+igd(j,1)+3*igd(j,2)
  end do
#endif
#if NDIM==3
  do j=1,np
     kg(j)=1+igd(j,1)+3*igd(j,2)+9*igd(j,3)
  end do
#endif
  do j=1,np
     igrid(j)=son(nbors_father_cells(ind_grid_part(j),kg(j)))
  end do

  ! Check if particles are entirely in level ilevel
  ok(1:np)=.true.
  do j=1,np
     ok(j)=ok(j).and.igrid(j)>0
  end do

  ! Compute parent cell position
  do idim=1,ndim
     do j=1,np
        if(ok(j))then
           icd(j,idim)=id(j,idim)-2*igd(j,idim)
        end if
     end do
  end do
#if NDIM==1
  do j=1,np
     if(ok(j))then
        icell(j)=1+icd(j,1)
     end if
  end do
#endif
#if NDIM==2
  do j=1,np
     if(ok(j))then
        icell(j)=1+icd(j,1)+2*icd(j,2)
     end if
  end do
#endif
#if NDIM==3
  do j=1,np
     if(ok(j))then
        icell(j)=1+icd(j,1)+2*icd(j,2)+4*icd(j,3)
     end if
  end do
#endif

  ! Compute parent cell adress
  do j=1,np
     if(ok(j))then
        indp(j)=ICELL_OF(igrid(j),icell(j))
     end if
  end do

  ! Remove mass from hydro cells
!$omp critical
  do j=1,np
     if(ok(j))then
        ksink=-idp(ind_part(j))
        r2=0d0
        do idim=1,ndim
           r2=r2+(xp(ind_part(j),idim)-xsink(ksink,idim))**2
        end do
        weight=exp(-r2/r2k(ksink))

        d=uold(indp(j),1)
        u=uold(indp(j),2)/d
#if NDIM>1
        v=uold(indp(j),3)/d
#endif
#if NDIM>2
        w=uold(indp(j),4)/d
#endif

        d_x=xp(ind_part(j),1)-xsink(ksink,1)
        d_y=xp(ind_part(j),2)-xsink(ksink,2)
        d_z=xp(ind_part(j),3)-xsink(ksink,3)
        !dr =sqrt(d_x*d_x+d_y*d_y+d_z*d_z)
        uc =u-vsink(ksink,1)
        vc =v-vsink(ksink,2)
        wc =w-vsink(ksink,3)

        !j_sp= d_x*uc + d_y*vc + d_z*wc
        jsink_new(ksink,1)=jsink_new(ksink,1) + (d_y*wc-d_z*vc)*d*vol_loc
        jsink_new(ksink,2)=jsink_new(ksink,2) + (d_z*uc-d_x*wc)*d*vol_loc
        jsink_new(ksink,3)=jsink_new(ksink,3) + (d_x*vc-d_y*uc)*d*vol_loc

     endif
  enddo
!$omp end critical

  do j=1,np
     ksink=-idp(ind_part(j))
  enddo

end subroutine kjhan_jet_AGN
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine kjhan_get_rho_star(ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
  use poisson_commons
  use cooling_module
#include "amr_index.h"
  implicit none
  integer::ilevel
  !------------------------------------------------------------------
  ! This routine computes the density field at level ilevel using
  ! the CIC scheme. Particles that are not entirely in
  ! level ilevel contribute also to the level density field
  ! (boundary particles) using buffer grids.
  ! Array rho_star is stored with:
  ! - rho_star containing the poisson source term fo stars
  !------------------------------------------------------------------
  integer::icpu,ind,i,info,nx_loc,ibound,idim
  real(dp)::dx,d_scale,scale,dx_loc
  real(dp)::dx_min,vol_min
  real(kind=8)::total,total_all,total2,total2_all,tms
  real(kind=8),dimension(2)::totals_in,totals_out

  if(.not. poisson)return
  if(numbtot(1,ilevel)==0)return

  ! Mesh spacing in that level
  dx=0.5D0**ilevel
  nx_loc=icoarse_max-icoarse_min+1
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale

  !--------------------------
  ! Initialize rho_star to zero
  !--------------------------
#ifndef _OPENMP
  do ind=1,twotondim
     do i=1,active(ilevel)%ngrid
   rho_star(ICELL_OF(active(ilevel)%igrid(i),ind))=0.0D0
     end do
  end do
#else
!$omp parallel do private(i,ind)
  do i=1,active(ilevel)%ngrid
     do ind=1,twotondim
        rho_star(ICELL_OF(active(ilevel)%igrid(i),ind))=0.0D0
     end do
  end do
#endif

  !-------------------------------------------------------
  ! Initialize rho_star to zero in virtual boundaries
  !-------------------------------------------------------
  do icpu=1,ncpu
!$omp parallel do private(i,ind)
   do i=1,reception(icpu,ilevel)%ngrid
     do ind=1,twotondim
        rho_star(ICELL_OF(reception(icpu,ilevel)%igrid(i),ind))=0.0D0
     end do
   end do
  end do

  !---------------------------------------------------------
  ! Compute star particle contribution to density field
  !---------------------------------------------------------
  ! Compute density due to current level particles
  call rhostar_from_current_level(ilevel)
  ! Update boudaries
  call make_virtual_reverse_dp(rho_star(1),ilevel)
  call make_virtual_fine_dp   (rho_star(1),ilevel)

  !----------------------------------------------------
  ! Reset rho_star in physical boundaries
  !----------------------------------------------------
  do ibound=1,nboundary
     do ind=1,twotondim
   do i=1,boundary(ibound,ilevel)%ngrid
      rho_star(ICELL_OF(boundary(ibound,ilevel)%igrid(i),ind))=0.0
   end do
     end do
  end do

end subroutine kjhan_get_rho_star
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine rhostar_from_current_level(ilevel)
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
  !------------------------------------------------------------------
  integer::igrid,jgrid,ipart,jpart,idim,icpu
  integer::i,ig,ip,npart1
  real(dp)::dx

#ifndef _OPENMP
  integer,dimension(1:nvector),save::ind_grid,ind_cell
  integer,dimension(1:nvector),save::ind_part,ind_grid_part
  real(dp),dimension(1:nvector,1:ndim),save::x0
#else
  integer,target, allocatable::Pind_grid(:,:),Pind_cell(:,:)
  integer,pointer::ind_grid(:),ind_cell(:)

  integer,target, allocatable:: Pind_part(:,:), Pind_grid_part(:,:)
  integer,pointer:: ind_part(:), ind_grid_part(:)

  real(dp),target, allocatable:: Px0(:,:,:)
  real(dp), pointer:: x0(:,:)
  common /openmp_g_r_s/ ind_grid,ind_cell,ind_part,ind_grid_part, x0
!$omp threadprivate(/openmp_g_r_s/)
  integer:: mythread, nthreads, npart3
  common /openmp_threads1/ mythread
  integer, dimension(:), allocatable:: nparticles, ptrhead
!$omp threadprivate(/openmp_threads1/)

!$omp parallel shared(nthreads)
  mythread = omp_get_thread_num()
  if(mythread.eq.0) nthreads = omp_get_num_threads()
!$omp end parallel
  allocate(Pind_part(1:nvector, 0: nthreads-1))
  allocate(Pind_cell(1:nvector, 0: nthreads-1))
  allocate(Pind_grid(1:nvector, 0: nthreads-1))
  allocate(Pind_grid_part(1:nvector, 0: nthreads-1))
  allocate(Px0(1:nvector, 1:ndim, 0: nthreads-1))
  allocate(nparticles(0:nthreads-1), ptrhead(0:nthreads-1))
!$omp parallel
  ind_part => Pind_part(:, mythread)
  ind_grid => Pind_grid(:, mythread)
  ind_cell => Pind_cell(:, mythread)
  ind_grid_part => Pind_grid_part(:, mythread)
  x0 => Px0(:, :, mythread)
!$omp end parallel
#endif

  ! Mesh spacing in that level
  dx=0.5D0**ilevel

  ! Loop over cpus
  do icpu=1,ncpu
!    if(numbl(icpu,ilevel).le.0) goto 11
     igrid=headl(icpu,ilevel)
     npart3 = numbl(icpu,ilevel)
#ifndef OMP_TEST
     call pthreadLinkedList(headl(icpu,ilevel), numbl(icpu,ilevel), nthreads, nparticles, ptrhead, next)
!$omp parallel private(npart3,igrid,jgrid,npart1,ipart,ip,ig,idim,i,jpart)
     npart3 = nparticles(mythread)
     igrid = ptrhead(mythread)
#endif
     ig=0
     ip=0
     do jgrid=1,npart3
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
                 call cic_star(ind_cell,ind_part,ind_grid_part,x0,ig,ip,ilevel)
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
        call cic_star(ind_cell,ind_part,ind_grid_part,x0,ig,ip,ilevel)
     end if
#ifndef OMP_TEST
!$omp end parallel
#endif
11  end do
  ! End loop over cpus
#ifdef _OPENMP
  deallocate(nparticles, ptrhead)
  deallocate(Pind_part)
  deallocate(Pind_cell)
  deallocate(Pind_grid)
  deallocate(Pind_grid_part)
  deallocate(Px0)
#endif

end subroutine rhostar_from_current_level
!##############################################################################
!##############################################################################
!##############################################################################
!##############################################################################
subroutine cic_star(ind_cell,ind_part,ind_grid_part,x0,ng,np,ilevel)
  use amr_commons
  use pm_commons
  use poisson_commons
  use hydro_commons, ONLY: mass_sph
#include "amr_index.h"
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
  ! Grid-based arrays
#ifndef _OPENMP
  integer ,dimension(1:nvector,1:threetondim),save::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim),save::nbors_father_grids
  ! Particle-based arrays
  logical ,dimension(1:nvector),save::ok
  real(dp),dimension(1:nvector),save::mmm
  real(dp),dimension(1:nvector),save::ttt
  real(dp),dimension(1:nvector),save::vol2
  real(dp),dimension(1:nvector,1:ndim),save::x,dd,dg
  integer ,dimension(1:nvector,1:ndim),save::ig,id,igg,igd,icg,icd
  real(dp),dimension(1:nvector,1:twotondim),save::vol
  integer ,dimension(1:nvector,1:twotondim),save::igrid,icell,indp,kg
#else
  integer ,dimension(1:nvector,1:threetondim)::nbors_father_cells
  integer ,dimension(1:nvector,1:twotondim)::nbors_father_grids
  ! Particle-based arrays
  logical ,dimension(1:nvector)::ok
  real(dp),dimension(1:nvector)::mmm
  real(dp),dimension(1:nvector)::ttt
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
#ifndef _OPENMP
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
#else
  do j=1,np
     do idim=1,ndim
       x(j,idim)=xp(ind_part(j),idim)/scale+skip_loc(idim)
       x(j,idim)=x(j,idim)-x0(ind_grid_part(j),idim)
       x(j,idim)=x(j,idim)/dx
     end do
  end do
#endif

  ! Gather particle mass
  do j=1,np
     mmm(j)=mp(ind_part(j))
  end do

  ! Initialize and gather particle birth epoch + type
  do j=1,np
     ttt(j)=0d0
     pt_arr(j)=PTYPE_DM
  end do
  if(star)then
     do j=1,np
       ttt(j)=tp(ind_part(j))
       pt_arr(j)=ptypep(ind_part(j))
     end do
  endif

  ! Check for illegal moves
  error=.false.
  do idim=1,ndim
     do j=1,np
       if(x(j,idim)<0.5D0.or.x(j,idim)>5.5D0)error=.true.
     end do
  end do
  if(error)then
     write(*,*)'problem in cic_amr'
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
#ifndef _OPENMP
  do idim=1,ndim
     do j=1,np
        dd(j,idim)=x(j,idim)+0.5D0
        id(j,idim)=dd(j,idim)
        dd(j,idim)=dd(j,idim)-id(j,idim)
        dg(j,idim)=1.0D0-dd(j,idim)
        ig(j,idim)=id(j,idim)-1
     end do
  end do
#else
  do j=1,np
     do idim=1,ndim
        dd(j,idim)=x(j,idim)+0.5D0
        id(j,idim)=dd(j,idim)
        dd(j,idim)=dd(j,idim)-id(j,idim)
        dg(j,idim)=1.0D0-dd(j,idim)
        ig(j,idim)=id(j,idim)-1
     end do
  end do
#endif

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

  ! Update mass density field
  do ind=1,twotondim
     do j=1,np
        ok(j)=igrid(j,ind)>0
     end do

     do j=1,np
        vol2(j)=mmm(j)*vol(j,ind)/vol_loc
     end do

     do j=1,np
   if(ok(j).and.pt_arr(j)==PTYPE_STAR)then
!$omp atomic update
      rho_star(indp(j,ind))=rho_star(indp(j,ind))+vol2(j)
   end if
     end do
  end do
!$omp flush


end subroutine cic_star
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine kjhan_quenching(ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
#include "amr_index.h"
  implicit none
  integer::ilevel
  !------------------------------------------------------------------------
  ! This routine selects regions which are eligible for SMBH formation.
  ! It is based on a stellar density threshold and on a stellar velocity
  ! dispersion threshold.
  ! On exit, flag2 array is set to 0 for AGN sites and to 1 otherwise.
  !------------------------------------------------------------------------
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(dp)::dx,dx_loc,scale,vol_loc
  real(dp)::str_d,tot_m,ave_u,ave_v,ave_w,sig_u,sig_v,sig_w
  character(len=16)::rar_site_env
  integer::rar_site_status
  logical::rar_site_log
  real(dp)::rar_cov(6),rar_dv(3)
  integer::igrid,jgrid,ipart,jpart,next_part,ind_cell,ind
  integer::i,ig,ip,npart1,npart2,icpu,nx_loc
  real(dp),dimension(1:3)::skip_loc
  integer,dimension(1:nvector)::ind_grid,ind_part,ind_grid_part

  if(numbtot(1,ilevel)==0)return
  if(verbose)write(*,111)ilevel

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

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

#if NDIM==3
  ! Gather star particles only.
  call get_environment_variable('RAR_SINK_SITE_LEDGER',rar_site_env,status=rar_site_status)
  rar_site_log=rar_site_status==0.and.rar_site_env=='1'

  ! Loop over grids
!$omp parallel do private(i,igrid,npart1,npart2, str_d, tot_m,ave_u, ave_v, ave_w,&
!$omp                   sig_u,sig_v,sig_w,ipart,jpart,next_part,ind,ind_cell,rar_cov,rar_dv)
  do i=1,active(ilevel)%ngrid
     igrid=active(ilevel)%igrid(i)
     ! Number of particles in the grid
     npart1=numbp(igrid)
     npart2=0

     ! Reset velocity moments
     str_d=0.0
     tot_m=0.0
     ave_u=0.0
     ave_v=0.0
     ave_w=0.0
     sig_u=0.0
     sig_v=0.0
     sig_w=0.0

     ! Count star particles
     if(npart1>0)then
   ipart=headp(igrid)
   ! Loop over particles
   do jpart=1,npart1
      ! Save next particle     <--- Very important !!!
      next_part=nextp(ipart)
      if(ptypep(ipart)==PTYPE_STAR)then
         npart2=npart2+1
         tot_m=tot_m+mp(ipart)
         ave_u=ave_u+mp(ipart)*vp(ipart,1)
         ave_v=ave_v+mp(ipart)*vp(ipart,2)
         ave_w=ave_w+mp(ipart)*vp(ipart,3)
      endif
      ipart=next_part  ! Go to next particle
   end do
     endif

     ! One star has exactly zero dispersion. For multiple stars avoid
     ! cancellation in <v^2> - <v>^2 when bulk motion dominates.
     str_d=tot_m/(2**ndim*vol_loc)*scale_nH
     rar_cov=0.d0
     if(npart2>1.and.str_d>0.1)then
       ave_u=ave_u/tot_m
       ave_v=ave_v/tot_m
       ave_w=ave_w/tot_m
        ipart=headp(igrid)
        do jpart=1,npart1
           if(ptypep(ipart)==PTYPE_STAR)then
              rar_dv=(vp(ipart,1:3)-[ave_u,ave_v,ave_w])*(scale_v/1.d5)
              rar_cov(1:3)=rar_cov(1:3)+mp(ipart)*rar_dv**2
              if(rar_site_log)rar_cov(4:6)=rar_cov(4:6)+mp(ipart)*rar_dv([1,1,2])*rar_dv([2,3,3])
           endif
           ipart=nextp(ipart)
        enddo
        rar_cov=rar_cov/tot_m
        sig_u=sqrt(rar_cov(1))
        sig_v=sqrt(rar_cov(2))
        sig_w=sqrt(rar_cov(3))
     endif
     do ind=1,twotondim
       ind_cell=ICELL_OF(igrid,ind)
       ! Stellar density above 0.1 H/cc and largest component dispersion above 20 km/s.
       if(str_d>0.1.and.MAX(sig_u,sig_v,sig_w)>20.)then
          flag2(ind_cell)=0
       else
          flag2(ind_cell)=1
       end if
     end do
     if(rar_site_log.and.str_d>0.1)then
        ! Step, rank, level, grid, star count, accepted, a, density,
        ! component dispersions, centred xx yy zz xy xz yz in (km/s)^2.
!$omp critical(rar_site_output)
        write(*,'(A,6(1X,I0),11(1X,ES25.16E3))') 'RAR_SINK_SITE_V1',nstep_coarse,myid,ilevel,igrid, &
             npart2,1-flag2(ind_cell),aexp,str_d,sig_u,sig_v,sig_w,rar_cov
!$omp end critical(rar_site_output)
     endif
  end do
!$omp end parallel do
  ! End loop over grids

#endif

111 format('  +Entering kjhan_quenching for level ',I2)

end subroutine kjhan_quenching
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine kjhan_growspin
  use amr_commons
  use pm_commons
  use hydro_commons
  implicit none
  !----------------------------------------------------------------------
  ! Description: This subroutine computes spin values
  ! Yohan Dubois, May 29th, 2013
  !----------------------------------------------------------------------
  ! local constants
  integer::isink
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,scale_m
  real(dp)::onethird,epsilon_r,alph=0.1d0,nu_ratio,fourpi,prefact
  real(dp)::mbh,dmcoarse,mdisc,dm,chi,ax2,ay2,az2,jsinknorm,amod,amod2,mass_8,t_nu1
  real(dp)::rwarp,rsg,msg,dmacc,ax1,ay1,az1,bhspinnorm,theta,reduction_factor
  real(dp)::ZZ1,ZZ2,r_lso,aac,jbh,jd,alpha,a01,chieps,yeartosec,dmini
  real(dp)::mbh2,dm2,dmdeplete,spinup

  if(.not. hydro)return
  if(ndim.ne.3)return
  if(nsink.eq.0)return

  if(verbose)write(*,*)' +Entering kjhan_growspin'

  yeartosec=3600d0*24d0*365d0
  onethird=1d0/3d0
  alpha=0.1d0 ! King Pringle Livio 2007 (alpha=0.1-0.4)
  a01=alpha/0.1d0
  nu_ratio=4d0*(1d0+7d0*alpha**2)/(4d0+alpha**2)/(2d0*alpha**2) ! Ogilvie (1999)
  fourpi=4d0*acos(-1d0)
  prefact=fourpi*6.67d-8*1.66d-24/(6.652d-25*3d10)

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3


!$omp parallel do private(isink,mdisc,dm,chi,dmcoarse, dmini,mbh,ax2,ay2,az2,&
!$omp                 jsinknorm, amod,ZZ1,ZZ2,r_lso,epsilon_r, chieps,mass_8,&
!$omp                 t_nu1,rwarp,rsg,msg,dmacc,ax1,ay1,az1,bhspinnorm,theta,&
!$omp                 aac,jbh, jd,amod2,dmdeplete,mbh2,spinup,dm2) schedule(dynamic)
  do isink=1,nsink

     mdisc=0d0
     dm   =0d0
     chi=MIN(dMBHoverdt(isink)/dMEdoverdt(isink),1d0)
     !if(mad_jet)reduction_factor=MIN(chi/X_floor,1d0)
     !YD: accreted mass over dt(ilevel). Coarse is actually not coarse but correspond to dt(ilevel)
     dmcoarse=dMsmbh_all(isink)*scale_m
     dmini=dmcoarse
     !YD: BH mass before gas accretion over dt(ilevel)
     mbh=msink(isink)*scale_m-dmcoarse
     !YD: I assume epsilon_r constant over dt(ilevel) (can be updated in the end of the routine for Eddington rate)

     ax2=jsink(isink,1)
     ay2=jsink(isink,2)
     az2=jsink(isink,3)
     jsinknorm=SQRT(ax2**2+ay2**2+az2**2)
     ax2=ax2/jsinknorm
     ay2=ay2/jsinknorm
     az2=az2/jsinknorm

     do while(dmcoarse.gt.0d0)

        !------------ Compute the anti-alignement criterion ------------------------------------------------
        amod=ABS(spinmag(isink))
        if(amod.ne.0d0)then

           ZZ1=1d0+(1d0-spinmag(isink)**2)**onethird*((1d0+spinmag(isink))**onethird &
                & +(1d0-spinmag(isink))**onethird)
           ZZ2=SQRT(3d0*spinmag(isink)**2+ZZ1**2)
           if(spinmag(isink).ge.0d0)then
              r_lso=3d0+ZZ2-SQRT((3d0-ZZ1)*(3d0+ZZ1+2d0*ZZ2))
           else
              r_lso=3d0+ZZ2+SQRT((3d0-ZZ1)*(3d0+ZZ1+2d0*ZZ2))
           endif
           epsilon_r=1d0-sqrt(1d0-2d0/(3d0*r_lso))
           !if(mad_jet)epsilon_r=epsilon_r*reduction_factor
           chieps=chi/(epsilon_r/0.1d0)

           mass_8=mbh/(1d8*2d33)
           t_nu1=5.3d5*amod**0.875*chieps**(-0.75)*nu_ratio**(-0.875) & ! Fanidakis et al. (2011), equation (19)
                & *a01**(-1.5)*mass_8**1.375                            ! expressed in years
           rwarp=6.4d3*amod**0.625d0*mass_8**0.125*chieps**(-0.25)*nu_ratio**(-0.625)/sqrt(a01) ! equation (15)

           if(selfgrav)then
              rsg=5d2*a01**(28d0/45d0)*mass_8**(-52d0/45d0)*chieps**(-22d0/45d0) ! Dotti et al (2013)
              if(rsg.lt.rwarp)then
                 msg=6d5*a01**(-1d0/45d0)*mass_8**(34d0/45d0)*chieps**(4d0/45d0)*2d33 ! in g Dotti et al (2013)
                 mdisc=msg
              else
                 !dmacc=fourpi*6.67d-8*mbh*1.66d-24/(0.1d0*6.652d-25*3d10)*chieps ! in g/s
                 dmacc=prefact*mbh/epsilon_r*chi ! in g/s
                 mdisc=dmacc*(t_nu1*yeartosec) ! in g
              endif
           else
              dmacc=prefact*mbh/epsilon_r*chi ! in g/s
              mdisc=dmacc*(t_nu1*yeartosec) ! in g
           endif

           ax1=bhspin(isink,1)
           ay1=bhspin(isink,2)
           az1=bhspin(isink,3)
           bhspinnorm=SQRT(ax1**2+ay1**2+az1**2)
           ax1=ax1/bhspinnorm
           ay1=ay1/bhspinnorm
           az1=az1/bhspinnorm
           theta=ax1*ax2+ay1*ay2+az1*az2

           if(spinmag(isink).ge.maxspin.and.theta.ge.0d0)then
              ! if alignement and max spin: Add up disc (dmcoarse) and BH AM to get the new BH AM
              dm=dmcoarse
           else
              ! if not: Add up disc (dm) and BH AM to get the new BH AM
              ! Repeat the step until dmcoarse is consumed
              !dm=MIN(mdisc,dmcoarse)
              !dm=MAX(MIN(mdisc,dmcoarse),dmcoarse*1d-3)
              dm=MIN(MAX(mdisc,dmini*1d-3),dmcoarse) ! no more than 1000 iterations to update one spin
           endif
           if(selfgrav.and.(rsg.lt.rwarp))then
              aac=dm/mbh*SQRT(rsg  )/amod
           else
              aac=dm/mbh*SQRT(rwarp)/amod
           endif

           ! J_BH is expressed in units of jbh=amod*G*mbh**2/clight
           jbh=1d0
           jd=2d0*jbh*aac

           if(-aac>theta)then
              ! Anti-alignement occurs: BH AM unit vector is the opposite of the total AM (BH+D)
              ! and BH spin becomes negative
              bhspin(isink,1) = ax1*jbh + ax2*jd
              bhspin(isink,2) = ay1*jbh + ay2*jd
              bhspin(isink,3) = az1*jbh + az2*jd
              ax1=bhspin(isink,1)
              ay1=bhspin(isink,2)
              az1=bhspin(isink,3)
              bhspinnorm=SQRT(ax1**2+ay1**2+az1**2)
              ax1=ax1/bhspinnorm
              ay1=ay1/bhspinnorm
              az1=az1/bhspinnorm
              if(spinmag(isink).gt.0d0) spinmag(isink)  = - spinmag(isink)
           else
              ! Alignement occurs: BH AM unit vector is the total AM (BH+D)
              ! and BH spin becomes positive
              bhspin(isink,1) = ax1*jbh + ax2*jd
              bhspin(isink,2) = ay1*jbh + ay2*jd
              bhspin(isink,3) = az1*jbh + az2*jd
              if(spinmag(isink).lt.0d0) spinmag(isink)  = - spinmag(isink)
           endif

           amod2=SQRT(bhspin(isink,1)**2+bhspin(isink,2)**2+bhspin(isink,3)**2)
           if(amod2.ne.0d0)then
              bhspin(isink,1:3)=bhspin(isink,1:3)/amod2
           else
              bhspin(isink,1:3)=0d0
           endif

        else
           ! if BH has no spin, it gets the gas AM direction (no warp by definition)
           dm=dmcoarse
           bhspin(isink,1:3)=jsink(isink,1:3)
        endif
        !------------ Compute the anti-alignement criterion ------------------------------------------------

        if(mad_jet.and.(chi.lt.X_floor))then
           ! Fourth-order polynomial fit to the spinup parameters of McKinney et al, 2012
           dmdeplete=dm
           mbh2=mbh
           do while(dmdeplete.gt.0d0)
              spinup=0.97166d0-12.0026d0*spinmag(isink)-4.04337d0*spinmag(isink)**2 &
                   & +5.81317d0*spinmag(isink)**3+2.50482d0*spinmag(isink)**4
              dm2=MIN(1d-2*mbh2/(abs(spinup)+1d-2),dmdeplete)
              spinmag(isink)=spinmag(isink)+spinup*dm2/mbh2
              mbh2=mbh2+dm2
              dmdeplete=dmdeplete-dm2
           enddo
        else
           !------------ Compute the radius of last stable orbit --------
           ZZ1=1d0+(1d0-spinmag(isink)**2)**onethird*((1d0+spinmag(isink))**onethird &
                & +(1d0-spinmag(isink))**onethird)
           ZZ2=SQRT(3d0*spinmag(isink)**2+ZZ1**2)
           ! spinmag is a signed amplitude
           ! depending on co(counter)-rotation with the surrounding gas
           if(spinmag(isink).ge.0d0)then
              r_lso=3d0+ZZ2-SQRT((3d0-ZZ1)*(3d0+ZZ1+2d0*ZZ2))
           else
              r_lso=3d0+ZZ2+SQRT((3d0-ZZ1)*(3d0+ZZ1+2d0*ZZ2))
           endif
           !------------ Compute the radius of last stable orbit --------

           !------------ Update spin value ------------------------------
           if((mbh+dm)/mbh.le.SQRT(r_lso))then
              spinmag(isink)=MIN(onethird*SQRT(r_lso)*mbh/(mbh+dm) &
                   & *(4d0-SQRT(3d0*r_lso*(mbh/(mbh+dm))**2-2d0)),maxspin)
           else
              spinmag(isink)=maxspin
           endif
           !------------ Update spin value ------------------------------
        endif

        mbh=mbh+dm
        dmcoarse=dmcoarse-dm
     enddo
     ! End of loop over dm

     ZZ1=1d0+(1d0-spinmag(isink)**2)**onethird*((1d0+spinmag(isink))**onethird &
          & +(1d0-spinmag(isink))**onethird)
     ZZ2=SQRT(3d0*spinmag(isink)**2+ZZ1**2)
     if(spinmag(isink).ge.0d0)then
        r_lso=3d0+ZZ2-SQRT((3d0-ZZ1)*(3d0+ZZ1+2d0*ZZ2))
     else
        r_lso=3d0+ZZ2+SQRT((3d0-ZZ1)*(3d0+ZZ1+2d0*ZZ2))
     endif
     eps_sink(isink)=1d0-sqrt(1d0-2d0/(3d0*r_lso))
  enddo

end subroutine kjhan_growspin
!###########################################################
!###########################################################
!###########################################################
!###########################################################
subroutine AGN_feedback
  use agn_feedback_deposition, only: agn_eddington_ratio, agn_reference_event, agn_reference_commit, agn_heat_ready, &
       agn_reference_receiver_ready, agn_reference_jet_speed_ok
  use snrt_agn_efficiency, only: snrt_transport_selected, snrt_agn_reference_active
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use amr_commons
  use pm_commons
  use hydro_commons
  implicit none
  !----------------------------------------------------------------------
  ! Description: This subroutine checks AGN events in cells where a
  ! sink particle lies.
  ! Yohan Dubois, December 15th, 2010
  !----------------------------------------------------------------------
  ! local constants
  integer::nAGN,iAGN,ilevel,ivar,info,feedback_error,feedback_error_all
  integer::nscalar,metal_slot,fields_work(nvar)
  integer,allocatable::scalar_fields(:)
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  logical ,dimension(:),allocatable::ok_blast_agn
  integer ,dimension(:),allocatable::ind_blast,iAGN_myid
  real(dp),dimension(:),allocatable::mAGN,vol_gas,mass_gas,vol_blast,mass_blast
  real(dp),dimension(:),allocatable::dMBH_AGN,dMEd_AGN,dMsmbh_AGN,EsaveAGN,Msmbh,spinmagAGN,eps_AGN
  real(dp),dimension(:,:),allocatable::xAGN,vAGN,jAGN,vloadAGN,cloadAGN,psy_norm
  real(dp),dimension(:,:),allocatable::reference_pending
  real(dp),dimension(:,:),allocatable::reference_pending_send,reference_pending_all
  real(dp),dimension(:),allocatable::reference_energy,reference_load,reference_deferred,reference_deferred_all
  logical,dimension(:),allocatable::reference_jet,reference_replay
  real(dp)::temp_blast
  integer,dimension(1:nsink)::itemp
  integer,dimension(:),allocatable::reference_touched_send,reference_touched_all
  integer::isort,isink,idim,ilun
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,scale_e,Mfrac
  logical::reference_model
  character(LEN=5)::nchar,ncharcpu
  character(LEN=80)::filename,filedir,filecmd
  real(dp),allocatable,dimension(:)::xdp
  integer::nblock,nresidual,istart,iend,nsink_loc

  ! Reference mode adds optional assumed-shape dummies to these external
  ! routines.  Keep an explicit interface here so the caller and callee
  ! agree on descriptors for the optional arrays while retaining the legacy
  ! explicit-shape contract for all mandatory arguments.
  interface
     subroutine average_AGN(xAGN,dMBH_AGN,dMEd_AGN,mAGN,jAGN,vol_gas,mass_gas,psy_norm,vol_blast, &
          mass_blast,ind_blast,nAGN,iAGN_myid,ok_blast_agn,EsaveAGN,vloadAGN,nscalar,scalar_fields, &
          metal_slot,cloadAGN,is_replay_ref,is_jet_ref,mload_ref)
       import :: dp
       integer :: nAGN,nscalar,metal_slot
       real(dp) :: xAGN(1:nAGN,1:3),dMBH_AGN(1:nAGN),dMEd_AGN(1:nAGN),mAGN(1:nAGN),jAGN(1:nAGN,1:3)
       real(dp) :: vol_gas(1:nAGN),mass_gas(1:nAGN),psy_norm(1:nAGN,2),vol_blast(1:nAGN),mass_blast(1:nAGN)
       integer :: ind_blast(1:nAGN),iAGN_myid(1:nAGN),scalar_fields(nscalar)
       logical :: ok_blast_agn(1:nAGN)
       real(dp) :: EsaveAGN(1:nAGN),vloadAGN(1:nAGN,1:3),cloadAGN(nAGN,nscalar)
       logical, optional, intent(in) :: is_replay_ref(:),is_jet_ref(:)
       real(dp), optional, intent(in) :: mload_ref(:)
     end subroutine average_AGN

     subroutine AGN_blast(xAGN,vAGN,dMsmbh_AGN,dMBH_AGN,dMEd_AGN,mAGN,jAGN,ind_blast,vol_gas, &
          psy_norm,vol_blast,nAGN,iAGN_myid,ok_blast_agn,EsaveAGN,spinmagAGN,eps_AGN,vloadAGN, &
          nscalar,scalar_fields,metal_slot,cloadAGN,is_replay_ref,is_jet_ref,EAGN_ref)
       import :: dp
       integer :: nAGN,nscalar,metal_slot
       real(dp) :: xAGN(1:nAGN,1:3),vAGN(1:nAGN,1:3),dMsmbh_AGN(1:nAGN),dMBH_AGN(1:nAGN)
       real(dp) :: dMEd_AGN(1:nAGN),mAGN(1:nAGN),jAGN(1:nAGN,1:3),vol_gas(1:nAGN)
       real(dp) :: psy_norm(1:nAGN,2),vol_blast(1:nAGN),EsaveAGN(1:nAGN)
       real(dp) :: spinmagAGN(1:nAGN),eps_AGN(1:nAGN),vloadAGN(1:nAGN,1:3),cloadAGN(nAGN,nscalar)
       integer :: ind_blast(1:nAGN),iAGN_myid(1:nAGN),scalar_fields(nscalar)
       logical :: ok_blast_agn(1:nAGN)
       logical, optional, intent(in) :: is_replay_ref(:),is_jet_ref(:)
       real(dp), optional, intent(in) :: EAGN_ref(:)
     end subroutine AGN_blast
  end interface

#ifdef SNRT
  reference_model=snrt_agn_reference_active()
  if (snrt_transport_selected().and..not.reference_model) then
     if (myid == 1) write(*,*) 'AGN source ownership conflict: legacy feedback plus live SNRT is not approved'
     call clean_stop
  end if
#else
  reference_model=.false.
#endif
  if(.not. hydro)return
  if(ndim.ne.3)return
  if(nsink.eq.0)return

  call agn_select_scalar_fields(fields_work,nscalar,metal_slot,feedback_error)
  allocate(scalar_fields(nscalar))
  scalar_fields=fields_work(1:nscalar)
  if(nener/=0)feedback_error=1
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(feedback_error,feedback_error_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
  feedback_error=feedback_error_all
#endif
  if(feedback_error/=0)then
     if(myid==1)write(*,*)'AGN requires a disjoint chemistry map and NENER=0'
     call clean_stop
  endif

  if(verbose)write(*,*)'  +Entering make_AGN'

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_e=scale_d*scale_l**3d0*scale_v**2d0

  ! Persist the complete pre-feedback AGN state once per coarse step.  This
  ! call precedes the feedback/reset section below, so rates, saved energy,
  ! gas angular momentum and the disk/spin diagnostics describe the same
  ! physical state.
  call dump_agn_coarse_state

  if(myid==1.and.nsink>0.and.sinkprops)then
     if(.not.(nstep_coarse==nstep_coarse_old.and.nstep_coarse>0))then
     call title(nstep_coarse,nchar)
     filename='sink_'//TRIM(nchar)//'.dat'
     ilun=ncpu*4+11
     open(unit=ilun,file=TRIM(filename),form='unformatted')
     write(ilun)nsink     ! Number of sink
     write(ilun)ndim      ! Number of dimensions
     write(ilun)aexp      ! expansion factor
     write(ilun)scale_l   ! length scale
     write(ilun)scale_d   ! density scale
     write(ilun)scale_t   ! time scale
     allocate(xdp(1:nsink))
     write(ilun)idsink(1:nsink) ! Identities
     write(ilun)msink (1:nsink) ! Masses
     do idim=1,ndim
        xdp(1:nsink)=xsink(1:nsink,idim)
        write(ilun)xdp    ! Positions
     enddo
     do idim=1,ndim
        xdp(1:nsink)=vsink(1:nsink,idim)
        write(ilun)xdp    ! Velocities
     enddo
     do idim=1,ndim
        xdp(1:nsink)=jsink(1:nsink,idim)
        write(ilun)xdp    ! gas AM
     enddo
     write(ilun)dMBHoverdt(1:nsink) ! Bondi accretion rate
     write(ilun)dMEdoverdt(1:nsink) ! Eddington accretion rate
     write(ilun)dMsmbh    (1:nsink) ! Total accreted mass
     write(ilun)d_avgptr  (1:nsink) ! Mean gas density
     write(ilun)c_avgptr  (1:nsink) ! Mean sound speed
     write(ilun)v_avgptr  (1:nsink) ! Relative BH-gas velocity
     write(ilun)Esave     (1:nsink) ! Energy saved from last coarse step
     do idim=1,ndim
        xdp(1:nsink)=bhspin(1:nsink,idim)
        write(ilun)xdp    ! BH AM
     enddo
     write(ilun)spinmag   (1:nsink) ! BH spin parameter
     write(ilun)eps_sink  (1:nsink) ! BH radiative efficiency
     write(ilun)t         ! Simulation time
     close(ilun)
     deallocate(xdp)
     endif
  endif

  ! Get only AGN that are in my CPU or close to the border of my cpu (huge speed-up!)
  call kjhan_getAGNonmyid(itemp,nAGN)

  ! Allocate the arrays for the position and the mass of the AGN in myid
  allocate(xAGN(1:nAGN,1:3),vAGN(1:nAGN,1:3),mAGN(1:nAGN),iAGN_myid(1:nAGN) &
       & ,dMBH_AGN(1:nAGN),dMEd_AGN(1:nAGN),dMsmbh_AGN(1:nAGN),Msmbh(1:nAGN),EsaveAGN(1:nAGN),jAGN(1:nAGN,1:3) &
       & ,spinmagAGN(1:nAGN),eps_AGN(1:nAGN),vloadAGN(1:nAGN,1:3),cloadAGN(1:nAGN,1:nscalar))
  xAGN=0d0; vAGN=0d0; mAGN=0d0; iAGN_myid=0; dMBH_AGN=0d0; dMEd_AGN=0d0; EsaveAGN=0d0; jAGN=0d0; spinmagAGN=0d0; eps_AGN=0d0

!$omp parallel do private(iAGN, isort)
  do iAGN=1,nAGN
     isort=itemp(iAGN)
     iAGN_myid(iAGN)=isort
     xAGN(iAGN,1)=xsink(isort,1)
     xAGN(iAGN,2)=xsink(isort,2)
     xAGN(iAGN,3)=xsink(isort,3)
     vAGN(iAGN,1)=vsink(isort,1)
     vAGN(iAGN,2)=vsink(isort,2)
     vAGN(iAGN,3)=vsink(isort,3)
     if(spin_bh)then
        jAGN(iAGN,1)=bhspin(isort,1)
        jAGN(iAGN,2)=bhspin(isort,2)
        jAGN(iAGN,3)=bhspin(isort,3)
     else
        jAGN(iAGN,1)=jsink(isort,1)
        jAGN(iAGN,2)=jsink(isort,2)
        jAGN(iAGN,3)=jsink(isort,3)
     endif
     Msmbh     (iAGN)=msink(isort)
     dMBH_AGN  (iAGN)=dMBH_coarse(isort)
     dMEd_AGN  (iAGN)=dMEd_coarse(isort)
     dMsmbh_AGN(iAGN)=dMsmbh(isort)
     EsaveAGN  (iAGN)=Esave (isort)
     spinmagAGN(iAGN)=spinmag(isort)
     eps_AGN   (iAGN)=eps_sink(isort)
  enddo

  ! Allocate arrays that are outputs of average_AGN (initialised in average_AGN)
  allocate(vol_gas(1:nAGN),mass_gas(1:nAGN),psy_norm(1:nAGN,1:2),vol_blast(1:nAGN),mass_blast(1:nAGN))
  allocate(ind_blast(1:nAGN),ok_blast_agn(1:nAGN))

  ! Reject invalid budgets before average_AGN removes any loaded gas.
  feedback_error=0
  if (.not. all(ieee_is_finite(dMBH_AGN)) .or. .not. all(ieee_is_finite(dMEd_AGN)) .or. &
       .not. all(ieee_is_finite(dMsmbh_AGN)) .or. .not. all(ieee_is_finite(EsaveAGN)) .or. &
       .not. all(ieee_is_finite(jAGN)) .or. .not. all(ieee_is_finite(vAGN)) .or. &
       .not. all(ieee_is_finite([f_ekAGN,eAGN_K,eAGN_T,T2maxAGN,X_floor,mloadAGN])) .or. &
       any(dMBH_AGN < 0d0) .or. any(dMEd_AGN < 0d0) .or. any(dMsmbh_AGN < 0d0) .or. &
       any(EsaveAGN < 0d0) .or. f_ekAGN < 0d0 .or. f_ekAGN > 1d0 .or. &
       mloadAGN < 0d0 .or. eAGN_K < 0d0 .or. eAGN_T < 0d0 .or. T2maxAGN <= 0d0 .or. X_floor <= 0d0) then
     feedback_error=1
  end if
  if(reference_model)then
     if(.not.all(ieee_is_finite(agn_mechanical_pending(:,1:nsink))).or. &
          any(agn_mechanical_pending(:,1:nsink)<0d0))feedback_error=1
  endif
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(feedback_error,feedback_error_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
  feedback_error=feedback_error_all
#endif
  if (feedback_error/=0) then
     if (myid==1) write(*,*) 'Invalid AGN feedback budget/configuration'
     call clean_stop
  end if

  if(reference_model)then
     ! Reference control keeps the physical partition separate from the
     ! legacy Esave ledger.  All four channels are physical/code-unit
     ! entitlements carried by the canonical sink slot.
     allocate(reference_pending(4,nAGN),reference_pending_send(4,nsink),reference_pending_all(4,nsink), &
          reference_energy(nAGN),reference_load(nAGN),reference_deferred(nsink),reference_deferred_all(nsink), &
          reference_jet(nAGN),reference_replay(nAGN),reference_touched_send(nsink),reference_touched_all(nsink))
     reference_pending=0d0; reference_energy=0d0; reference_load=0d0
     reference_jet=.false.; reference_replay=.false.; ok_blast_agn=.false.; EsaveAGN=0d0
     do iAGN=1,nAGN
        isort=iAGN_myid(iAGN)
        reference_pending(:,iAGN)=agn_mechanical_pending(:,isort)
        call agn_reference_event(reference_pending(:,iAGN),Msmbh(iAGN),jetfrac,reference_energy(iAGN), &
             reference_load(iAGN),reference_jet(iAGN),reference_replay(iAGN))
        reference_energy(iAGN)=reference_energy(iAGN)/scale_e
        if(reference_energy(iAGN)>0d0)ok_blast_agn(iAGN)=.true.
     enddo

     ! The same averaging/deposition geometry is used, but its mode and
     ! energy/loading inputs are explicit rather than reconstructed from
     ! legacy rates or Esave.
     call average_AGN(xAGN,dMBH_AGN,dMEd_AGN,mAGN,jAGN,vol_gas,mass_gas,psy_norm,vol_blast, &
          mass_blast,ind_blast,nAGN,iAGN_myid,ok_blast_agn,EsaveAGN,vloadAGN,nscalar,scalar_fields, &
          metal_slot,cloadAGN,reference_replay,reference_jet,reference_load)
     ! Use one receiver predicate for both deposition eligibility and ledger
     ! commit.  Replay uses the thermal bubble volume; fresh events require
     ! the unique local donor/receiver cell.
     do iAGN=1,nAGN
        ok_blast_agn(iAGN)=agn_reference_receiver_ready(reference_replay(iAGN),ok_blast_agn(iAGN), &
             vol_gas(iAGN),ind_blast(iAGN))
     enddo
     feedback_error=0
     do iAGN=1,nAGN
        if(reference_jet(iAGN).and.ok_blast_agn(iAGN).and.sum(jAGN(iAGN,:)**2)<=0d0)feedback_error=1
     enddo
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(feedback_error,feedback_error_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
     feedback_error=feedback_error_all
#endif
     if(feedback_error/=0)then
        if(myid==1)write(*,*)'Reference AGN jet has no finite direction; refusing starvation fallback'
        call clean_stop
     endif

     ! Heat is released only when the existing temperature trigger is met.
     ! Replay and jet events are selected by the channel-priority ledger and
     ! do not pass through this thermal gate.
     do iAGN=1,nAGN
        if(ok_blast_agn(iAGN).and..not.reference_replay(iAGN).and..not.reference_jet(iAGN))then
           ok_blast_agn(iAGN)=agn_heat_ready(reference_energy(iAGN),mass_gas(iAGN), &
                scale_T2,gamma,TAGN)
        endif
     enddo

     call AGN_blast(xAGN,vAGN,dMsmbh_AGN,dMBH_AGN,dMEd_AGN,mAGN,jAGN,ind_blast,vol_gas, &
          psy_norm,vol_blast,nAGN,iAGN_myid,ok_blast_agn,EsaveAGN,spinmagAGN,eps_AGN,vloadAGN, &
          nscalar,scalar_fields,metal_slot,cloadAGN,reference_replay,reference_jet,reference_energy)

     ! AGN_blast returns deferred code energy per local AGN.  Reference
     ! liability is stored in physical erg and reduced once by sink slot.
     reference_deferred=0d0
     do iAGN=1,nAGN
        if(ok_blast_agn(iAGN))then
           isort=iAGN_myid(iAGN)
           reference_deferred(isort)=reference_deferred(isort)+EsaveAGN(iAGN)*scale_e
        endif
     enddo
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(reference_deferred,reference_deferred_all,nsink,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#else
     reference_deferred_all=reference_deferred
#endif
     feedback_error=0
     reference_pending_send=0d0
     reference_touched_send=0
     do iAGN=1,nAGN
        if(ok_blast_agn(iAGN))then
           isort=iAGN_myid(iAGN)
           call agn_reference_commit(reference_pending(:,iAGN),reference_jet(iAGN),reference_replay(iAGN),.true., &
                reference_deferred_all(isort),feedback_error_all)
           feedback_error=max(feedback_error,feedback_error_all)
           reference_pending_send(:,isort)=reference_pending(:,iAGN)
           reference_touched_send(isort)=1
           dMsmbh(isort)=0d0
        endif
     enddo
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(feedback_error,feedback_error_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
     feedback_error=feedback_error_all
#endif
     if(feedback_error/=0)then
        if(myid==1)write(*,*)'Invalid AGN reference event commit'
        call clean_stop
     endif
     ! The border-list optimization means a sink is not present in every
     ! rank's local iAGN list.  Publish the committed state by sink slot;
     ! MAX is safe because all ranks that touched one sink commit the same
     ! post-event value, while untouched ranks send zero.
#ifndef WITHOUTMPI
     call MPI_ALLREDUCE(reference_touched_send,reference_touched_all,nsink,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
     call MPI_ALLREDUCE(reference_pending_send,reference_pending_all,4*nsink,MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,info)
#else
     reference_touched_all=reference_touched_send
     reference_pending_all=reference_pending_send
#endif
     if(.not.all(ieee_is_finite(reference_pending_all)).or.any(reference_pending_all<0d0))then
        if(myid==1)write(*,*)'Invalid rank-consensus AGN reference pending ledger'
        call clean_stop
     endif
     do isink=1,nsink
        if(reference_touched_all(isink)>0)agn_mechanical_pending(:,isink)=reference_pending_all(:,isink)
     enddo
     ! dMsmbh remains a diagnostic only; deferred/channel ledgers are the
     ! authoritative replay state for this comparison model.
#ifndef WITHOUTMPI
     dMsmbh_new=dMsmbh
     call MPI_ALLREDUCE(dMsmbh_new,dMsmbh_all,nsink,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,info)
     dMsmbh=dMsmbh_all
#endif
     dMBH_coarse=0d0; dMEd_coarse=0d0
     deallocate(reference_pending,reference_pending_send,reference_pending_all,reference_energy,reference_load, &
          reference_deferred,reference_deferred_all,reference_jet,reference_replay,reference_touched_send, &
          reference_touched_all)
  else
     ! Legacy/MAD path remains unchanged and retains its Esave semantics.
     ok_blast_agn(1:nAGN)=.false.
!$omp parallel do private(iAGN, Mfrac)
     do iAGN=1,nAGN
        if(agn_eddington_ratio(dMBH_AGN(iAGN),dMEd_AGN(iAGN)).lt.X_floor .and. EsaveAGN(iAGN).eq.0d0)then
           Mfrac=0d0
           if (Msmbh(iAGN)>dMsmbh_AGN(iAGN)) &
                Mfrac=dMsmbh_AGN(iAGN)/(Msmbh(iAGN)-dMsmbh_AGN(iAGN))
           if(Mfrac.ge.jetfrac)ok_blast_agn(iAGN)=.true.
        endif
     enddo

     ! Compute some averaged quantities before doing the AGN energy input
     call average_AGN(xAGN,dMBH_AGN,dMEd_AGN,mAGN,jAGN,vol_gas,mass_gas,psy_norm,vol_blast &
          & ,mass_blast,ind_blast,nAGN,iAGN_myid,ok_blast_agn,EsaveAGN,vloadAGN,nscalar,scalar_fields,metal_slot,cloadAGN)

     ! Check if AGN goes into thermal blast wave mode
!!$omp parallel do private(iAGN, temp_blast)
     do iAGN=1,nAGN
        if(agn_eddington_ratio(dMBH_AGN(iAGN),dMEd_AGN(iAGN)) .ge. X_floor .and. EsaveAGN(iAGN).eq.0d0)then
           ! Compute estimated average temperature in the blast
           temp_blast=0.0
           if(vol_gas(iAGN)>0.0)then
              temp_blast=eAGN_T*1d12*dMsmbh_AGN(iAGN)/mass_gas(iAGN)
           else
              if(ind_blast(iAGN)>0)then
                 temp_blast=eAGN_T*1d12*dMsmbh_AGN(iAGN)/mass_blast(iAGN)
              endif
           endif
           if(temp_blast>TAGN)then
              ok_blast_agn(iAGN)=.true.
           endif
        endif
     end do

     ! Modify hydro quantities to account for a Sedov blast wave
     call AGN_blast(xAGN,vAGN,dMsmbh_AGN,dMBH_AGN,dMEd_AGN,mAGN,jAGN,ind_blast,vol_gas &
          & ,psy_norm,vol_blast,nAGN,iAGN_myid,ok_blast_agn,EsaveAGN,spinmagAGN,eps_AGN,vloadAGN,nscalar,scalar_fields,metal_slot,cloadAGN)

     ! Reset total accreted mass if AGN input has been done
!!$omp parallel do private(iAGN, isort)
     do iAGN=1,nAGN
        if(ok_blast_agn(iAGN))then
           isort=iAGN_myid(iAGN)
           dMsmbh(isort)=0d0
        endif
     end do
     ! Important: initialise coarse Bondi and Eddington mass for the next coarse step
#ifndef WITHOUTMPI
     dMsmbh_new=dMsmbh
     call MPI_ALLREDUCE(dMsmbh_new,dMsmbh_all,nsink,MPI_DOUBLE_PRECISION,MPI_MIN,MPI_COMM_WORLD,info)
     dMsmbh=dMsmbh_all
#endif
     dMBH_coarse=0d0; dMEd_coarse=0d0
     ! Important: save the energy for the next time step that has not been put in the current time step
#ifndef WITHOUTMPI
     Esave_new=0d0
!!$omp parallel do private(iAGN, isink)
     do iAGN=1,nAGN
        isink=iAGN_myid(iAGN)
        Esave_new(isink)=EsaveAGN(iAGN)
     enddo
     call MPI_ALLREDUCE(Esave_new,Esave_all,nsink,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
     Esave= Esave_all
#else
     Esave=EsaveAGN
#endif
  endif

  ! Deallocate everything
  deallocate(vol_gas,mass_gas,psy_norm,vol_blast,mass_blast)
  deallocate(ind_blast)
  deallocate(xAGN,vAGN,vloadAGN,cloadAGN,scalar_fields,mAGN,jAGN)
  deallocate(iAGN_myid,ok_blast_agn,dMBH_AGN,dMEd_AGN,dMsmbh_AGN,Msmbh,EsaveAGN)
  deallocate(spinmagAGN,eps_AGN)

  ! Update hydro quantities for split cells
  do ilevel=nlevelmax,levelmin,-1
     call upload_fine(ilevel)
#ifdef SOLVERmhd
     do ivar=1,nvar+3
#else
     do ivar=1,nvar
#endif
   call make_virtual_fine_dp(uold(1,ivar),ilevel)
     enddo
  enddo

end subroutine AGN_feedback
!################################################################
!################################################################
!################################################################
!################################################################
subroutine average_AGN(xAGN,dMBH_AGN,dMEd_AGN,mAGN,jAGN,vol_gas,mass_gas,psy_norm,vol_blast &
     & ,mass_blast,ind_blast,nAGN,iAGN_myid,ok_blast_agn,EsaveAGN,vloadAGN,nscalar,scalar_fields,metal_slot,cloadAGN, &
     & is_replay_ref,is_jet_ref,mload_ref)
  use agn_feedback_deposition, only: agn_eddington_ratio, agn_jet_geometry, agn_contains_donor, &
       agn_withdraw_cell, agn_pack_load, agn_unpack_load
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use pm_commons
  use amr_commons
  use hydro_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  !------------------------------------------------------------------------
  ! This routine average the hydro quantities inside the AGN bubble
  ! Jet case   : remove some gas from the BH's cell
  ! Thermal case: get the mass of gas in the AGN bubble
  ! Yohan Dubois, December 15th, 2010
  !------------------------------------------------------------------------
  integer::ilevel,ncache,nAGN,j,iAGN,ind,ix,iy,iz,ngrid
  integer::i,isink,nx_loc,igrid,info,nscalar,metal_slot,donor_error,donor_error_all,cell_ierr
  integer::scalar_fields(nscalar),owner_hits(nAGN),owner_send(nsink),owner_all(nsink)
  real(dp)::cloadAGN(nAGN,nscalar),donor_row(nvar),weights(2),axis(3)
  real(dp)::geometry_send(4,nsink),geometry_all(4,nsink)
  real(dp)::load_send(4+nscalar,nsink),load_all(4+nscalar,nsink)
! integer,dimension(1:nvector)::ind_grid,ind_cell
! logical ,dimension(1:nvector)::ok
  integer,target, allocatable, dimension(:,:)::Pind_grid,Pind_cell
  logical ,target, allocatable, dimension(:,:)::Pok
  integer,pointer,  dimension(:)::ind_grid,ind_cell
  logical ,pointer,  dimension(:)::ok
  common /com_average_AGN/ ind_grid,ind_cell,ok
!$omp threadprivate(/com_average_AGN/)
  integer:: mythread, nthreads
  common /omp_threads_agn/ mythread
!$omp threadprivate(/omp_threads_agn/)
  real(dp),target, allocatable, dimension(:,:)::Pvol_gas,Pmass_gas
  real(dp),target, allocatable::Ppsy_norm(:,:,:)
  real(dp),pointer,  dimension(:)::Tvol_gas,Tmass_gas
  real(dp),pointer::Tpsy_norm(:,:)
  common /com_av_agn/ Tvol_gas,Tmass_gas,Tpsy_norm
!$omp threadprivate(/com_av_agn/)

  real(dp), dimension(1:nAGN)::vol_gas,mass_gas
  real(dp)::psy_norm(nAGN,2)
  real(dp)::x,y,z,dr_AGN,d,u,v,w,ek,u2,v2,w2,dr_cell
  real(dp)::scale,dx,dxx,dyy,dzz,dx_min,dx_loc,vol_loc,rmax2,rmax
  real(dp)::x_half,y_half,z_half,x_box,y_box,z_box
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(dp),dimension(1:3)::xbound,skip_loc
  real(dp),dimension(1:twotondim,1:3)::xc
  integer ,dimension(1:nAGN)::ind_blast,iAGN_myid
  real(dp),dimension(1:nAGN)::vol_blast,mass_blast,mAGN
  real(dp):: mAGNi
  real(dp),dimension(1:nAGN)::dMBH_AGN,dMEd_AGN,EsaveAGN,X_radio
  real(dp),dimension(1:nAGN,1:3)::xAGN,vloadAGN,jAGN

  logical ,dimension(1:nAGN)::ok_blast_agn
  real(dp)::jtot,j_x,j_y,j_z,drjet,dzjet,psy
  real(dp)::eint,ekk
  integer :: nbin, nbx, nby, nbz, ibx, iby, ibz, jbx, jby, jbz
  integer :: donor_bin_reach
  real(dp) :: inv_bin_size, bin_xmin, bin_ymin, bin_zmin
  integer, allocatable :: bin_head(:,:,:), agn_next(:)
  integer :: nAGN_local
  integer, allocatable :: agn_local(:)
  logical, optional, intent(in) :: is_replay_ref(:),is_jet_ref(:)
  real(dp), optional, intent(in) :: mload_ref(:)
  logical :: reference_call,replay_i,jet_i

  if(verbose)write(*,*)'  +Entering average_AGN'
  reference_call=present(is_replay_ref).or.present(is_jet_ref).or.present(mload_ref)
  if(reference_call.and..not.(present(is_replay_ref).and.present(is_jet_ref).and.present(mload_ref)))then
     if(myid==1)write(*,*)'Incomplete AGN reference averaging arguments'
     call clean_stop
  endif
  if(reference_call)then
     if(size(is_replay_ref)/=nAGN.or.size(is_jet_ref)/=nAGN.or.size(mload_ref)/=nAGN)then
        if(myid==1)write(*,*)'AGN reference event arrays have inconsistent size'
        call clean_stop
     endif
  endif
!$omp parallel shared(nthreads)
  mythread = omp_get_thread_num()
  if(mythread.eq.0) nthreads = omp_get_num_threads()
!$omp end parallel
  allocate(Pind_cell(1:nvector, 0: nthreads-1))
  allocate(Pind_grid(1:nvector, 0: nthreads-1))
  allocate(Pok(1:nvector, 0: nthreads-1))
  allocate(Pvol_gas(1:nAGN, 0: nthreads-1))
  allocate(Pmass_gas(1:nAGN, 0: nthreads-1))
  allocate(Ppsy_norm(1:nAGN,1:2, 0: nthreads-1))
!$omp parallel
  ind_grid => Pind_grid(:, mythread)
  ind_cell => Pind_cell(:, mythread)
  ok => Pok(:, mythread)
  Tvol_gas => Pvol_gas(:, mythread)
  Tmass_gas => Pmass_gas(:,  mythread)
  Tpsy_norm => Ppsy_norm(:,:, mythread)
!$omp end parallel


  ! Mesh spacing in that level
  xbound(1:3)=(/dble(nx),dble(ny),dble(nz)/)
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  skip_loc(1)=dble(icoarse_min)
  skip_loc(2)=dble(jcoarse_min)
  skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_min=scale*0.5D0**nlevelmax
  x_half=scale*xbound(1)/2.0; y_half=scale*xbound(2)/2.0; z_half=scale*xbound(3)/2.0
  x_box =scale*xbound(1); y_box =scale*xbound(2); z_box =scale*xbound(3)

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

!$omp parallel do private(iAGN)
  do iAGN=1,nAGN
     X_radio(iAGN)=agn_eddington_ratio(dMBH_AGN(iAGN),dMEd_AGN(iAGN))
  enddo

  ! Maximum radius of the ejecta
  rmax=MAX(1d0*dx_min*scale_l/aexp,rAGN*3.08d21)
  rmax=rmax/scale_l
  rmax2=rmax*rmax

  ! Build spatial bins for AGN
  if(ordering=='ksection') then
     ! Local domain binning: cover domain + rmax halo
     bin_xmin = bisec_cpubox_min(myid,1) - rmax
     bin_ymin = bisec_cpubox_min(myid,2) - rmax
     bin_zmin = bisec_cpubox_min(myid,3) - rmax
     inv_bin_size = 1.0d0 / (3.0d0 * rmax)  ! bin_size ~ 3*rmax
     nbx = max(1, int((bisec_cpubox_max(myid,1) - bisec_cpubox_min(myid,1) + 2*rmax) * inv_bin_size) + 1)
     nby = max(1, int((bisec_cpubox_max(myid,2) - bisec_cpubox_min(myid,2) + 2*rmax) * inv_bin_size) + 1)
     nbz = max(1, int((bisec_cpubox_max(myid,3) - bisec_cpubox_min(myid,3) + 2*rmax) * inv_bin_size) + 1)
     allocate(bin_head(nbx,nby,nbz), agn_next(max(1,nAGN)))
     bin_head=0; agn_next=0
     ! Only bin AGN within local domain + rmax halo
     nAGN_local = 0
     allocate(agn_local(max(1,nAGN)))
     do iAGN=1,nAGN
        if(xAGN(iAGN,1) >= bin_xmin .and. xAGN(iAGN,1) < bisec_cpubox_max(myid,1)+rmax .and. &
           xAGN(iAGN,2) >= bin_ymin .and. xAGN(iAGN,2) < bisec_cpubox_max(myid,2)+rmax .and. &
           xAGN(iAGN,3) >= bin_zmin .and. xAGN(iAGN,3) < bisec_cpubox_max(myid,3)+rmax) then
           ibx = max(1, min(nbx, int((xAGN(iAGN,1)-bin_xmin)*inv_bin_size)+1))
           iby = max(1, min(nby, int((xAGN(iAGN,2)-bin_ymin)*inv_bin_size)+1))
           ibz = max(1, min(nbz, int((xAGN(iAGN,3)-bin_zmin)*inv_bin_size)+1))
           agn_next(iAGN) = bin_head(ibx,iby,ibz)
           bin_head(ibx,iby,ibz) = iAGN
           nAGN_local = nAGN_local + 1
        end if
     end do
     deallocate(agn_local)
     nbin = max(nbx, nby, nbz)  ! for neighbor loop limits
  else
     ! Global binning (hilbert or other orderings)
     bin_xmin = 0.0d0; bin_ymin = 0.0d0; bin_zmin = 0.0d0
     nbin = max(1, min(128, int(boxlen/rmax)))
     nbx = nbin; nby = nbin; nbz = nbin
     inv_bin_size = dble(nbin) / boxlen
     allocate(bin_head(nbin,nbin,nbin), agn_next(max(1,nAGN)))
     bin_head=0; agn_next=0
     do iAGN=1,nAGN
        ibx=max(1,min(nbin,int(xAGN(iAGN,1)*inv_bin_size)+1))
        iby=max(1,min(nbin,int(xAGN(iAGN,2)*inv_bin_size)+1))
        ibz=max(1,min(nbin,int(xAGN(iAGN,3)*inv_bin_size)+1))
        agn_next(iAGN)=bin_head(ibx,iby,ibz)
        bin_head(ibx,iby,ibz)=iAGN
     end do
  end if

  ! Initialize the averaged variables
  vol_gas=0d0;mass_gas=0d0;vol_blast=0d0;mass_blast=0d0;ind_blast=-1;psy_norm=0d0
  vloadAGN=0d0;cloadAGN=0d0;mAGN=0d0;owner_hits=0
!#########################################################################################################
! STATUS:
! mass_blast, ind_blast, vol_blast: global return variables of iAGN but only once saved when iAGN is completely contained by
!                                   the lowest grid cell
! vol_gas, mass_gas, psy_norm: global return variables of iAGN and possibly added several times

! STRATEGY:
! vol_blast, ind_blast, mass_blast ==> let it be.
! vol_gas, mass_gas, psy_norm ==> use thread-local array variables and broadcast the sum to global array variables.
!#########################################################################################################
  Pvol_gas=0d0;Pmass_gas=0d0;Ppsy_norm=0d0

  ! Loop over levels
  do ilevel=levelmin,nlevelmax
     ! Computing local volume (important for averaging hydro quantities)
     dx=0.5D0**ilevel
     dx_loc=dx*scale
     vol_loc=dx_loc**ndim
     ! A coarse donor centre can lie farther than rmax from its sink. The
     ! containing-cell lookup must cover half a cell, not only the physical
     ! injection radius. Geometry below still uses the unchanged rmax.
     donor_bin_reach=max(1,ceiling(0.5d0*dx_loc*inv_bin_size))
     ! Cells center position relative to grid center position
     do ind=1,twotondim
        iz=(ind-1)/4
        iy=(ind-1-4*iz)/2
        ix=(ind-1-2*iy-4*iz)
        xc(ind,1)=(dble(ix)-0.5D0)*dx
        xc(ind,2)=(dble(iy)-0.5D0)*dx
        xc(ind,3)=(dble(iz)-0.5D0)*dx
     end do
     ! Loop over grids
     ncache=active(ilevel)%ngrid
!$omp parallel do private(iAGN,igrid,ngrid,i,ind,x,y,z,dxx,dyy,dzz,replay_i,jet_i,&
!$omp                  dr_AGN,dr_cell,jtot,j_x,j_y,j_z,dzjet,drjet,psy,d,u,v,w,&
!$omp                  ekk,eint,ibx,iby,ibz,jbx,jby,jbz,weights,axis) schedule(dynamic)
     do igrid=1,ncache,nvector
       ngrid=MIN(nvector,ncache-igrid+1)
       do i=1,ngrid
          ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
       end do
       ! Loop over cells
       do ind=1,twotondim
          do i=1,ngrid
             ind_cell(i)=ICELL_OF(ind_grid(i),ind)
          enddo
          ! Flag leaf cells
          do i=1,ngrid
             ok(i)=son(ind_cell(i))==0
          end do
          do i=1,ngrid
             if(ok(i))then
               ! Get gas cell position
               x=(xg(ind_grid(i),1)+xc(ind,1)-skip_loc(1))*scale
               y=(xg(ind_grid(i),2)+xc(ind,2)-skip_loc(2))*scale
               z=(xg(ind_grid(i),3)+xc(ind,3)-skip_loc(3))*scale
               ! Find cell's spatial bin
               ibx=max(1,min(nbx,int((x-bin_xmin)*inv_bin_size)+1))
               iby=max(1,min(nby,int((y-bin_ymin)*inv_bin_size)+1))
               ibz=max(1,min(nbz,int((z-bin_zmin)*inv_bin_size)+1))
               ! Include the containing donor even when its cell is coarse.
               do jbz=max(1,ibz-donor_bin_reach),min(nbz,ibz+donor_bin_reach)
               do jby=max(1,iby-donor_bin_reach),min(nby,iby+donor_bin_reach)
               do jbx=max(1,ibx-donor_bin_reach),min(nbx,ibx+donor_bin_reach)
                  iAGN=bin_head(jbx,jby,jbz)
                  do while(iAGN > 0)
                  dxx=x-xAGN(iAGN,1)
                  dyy=y-xAGN(iAGN,2)
                  dzz=z-xAGN(iAGN,3)
                  dr_AGN=dxx*dxx+dyy*dyy+dzz*dzz
                  ! Fortran logical operators need not short-circuit. Read
                  ! optional event arrays only after the presence branch.
                  replay_i=.false.; jet_i=.false.
                  if(reference_call)then
                     replay_i=is_replay_ref(iAGN)
                     jet_i=is_jet_ref(iAGN)
                  endif
                  if(agn_contains_donor([dxx,dyy,dzz],dx_loc))then
                     ! One half-open leaf should own the donor. Record ties
                     ! without an OMP race and reject before any mass removal.
!$omp critical(agn_donor_location)
                     owner_hits(iAGN)=owner_hits(iAGN)+1
                     ind_blast(iAGN)=ind_cell(i)
                     vol_blast(iAGN)=vol_loc
                     mass_blast(iAGN)=vol_loc*uold(ind_cell(i),1)
!$omp end critical(agn_donor_location)
                  endif

                  ! ------------------------------------------
                  ! case 0: Some energy has not been released
                  ! ------------------------------------------
                  if((.not.reference_call.and.EsaveAGN(iAGN).gt.0d0).or. &
                       (reference_call.and.replay_i))then
                     if(dr_AGN.le.rmax2)then
                       Tvol_gas (iAGN)=Tvol_gas (iAGN)+vol_loc*uold(ind_cell(i),1)
                     endif


                  ! ------------------------------------------
                  ! case 1: All energy has been released in
                  ! previous time step -> choose between kinetic
                  ! or thermal feedback
                  ! ------------------------------------------
                  else

                     ! ------------------------------------------
                     ! Jet feedback
                     ! ------------------------------------------
                     if((.not.reference_call.and.X_radio(iAGN).lt.X_floor).or. &
                          (reference_call.and.jet_i))then

                       if(ok_blast_agn(iAGN))then
                          jtot=sqrt(jAGN(iAGN,1)**2+jAGN(iAGN,2)**2+jAGN(iAGN,3)**2)
                          if(jtot.gt.0d0)then
                            call agn_jet_geometry([dxx,dyy,dzz],jAGN(iAGN,:),rmax,weights,axis)
                            if(any(weights>0d0))then
                               Tvol_gas(iAGN)=Tvol_gas(iAGN)+vol_loc
                               Tpsy_norm(iAGN,:)=Tpsy_norm(iAGN,:)+weights*vol_loc
                            endif

                            ! If no spin for the jet then put all thermal
                          else
                            if(dr_AGN.le.rmax2) then
                               Tvol_gas(iAGN)=Tvol_gas(iAGN)+vol_loc
                            endif

                          endif
                        endif

                        ! ------------------------------------------
                        ! Thermal feedback
                        ! ------------------------------------------
                      else
                         if(dr_AGN.le.rmax2)then
                            Tvol_gas (iAGN)=Tvol_gas (iAGN)+vol_loc*uold(ind_cell(i),1)
                            Tmass_gas(iAGN)=Tmass_gas(iAGN)+vol_loc*uold(ind_cell(i),1)
                         endif

                      endif
                   endif
                  iAGN=agn_next(iAGN)
                  end do ! while
               end do ! jbx
               end do ! jby
               end do ! jbz
              endif
      end do

   end do
   ! End loop over cells
     end do
     ! End loop over grids
  end do
  ! End loop over levels

  ! Geometry/owner consensus FIRST, before sequential donor extraction.
  geometry_send=0d0; owner_send=0
  do iAGN=1,nAGN
     isink=iAGN_myid(iAGN)
     geometry_send(1,isink)=sum(Pvol_gas(iAGN,:))
     geometry_send(2,isink)=sum(Pmass_gas(iAGN,:))
     geometry_send(3,isink)=sum(Ppsy_norm(iAGN,1,:))
     geometry_send(4,isink)=sum(Ppsy_norm(iAGN,2,:))
     owner_send(isink)=owner_hits(iAGN)
  enddo
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(geometry_send,geometry_all,4*nsink,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
  call MPI_ALLREDUCE(owner_send,owner_all,nsink,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,info)
#else
  geometry_all=geometry_send; owner_all=owner_send
#endif
  donor_error=0
  do iAGN=1,nAGN
     isink=iAGN_myid(iAGN)
     vol_gas(iAGN)=geometry_all(1,isink)
     mass_gas(iAGN)=geometry_all(2,isink)
     psy_norm(iAGN,:)=geometry_all(3:4,isink)
     if(reference_call)then
        jet_i=is_jet_ref(iAGN)
     else
        jet_i=EsaveAGN(iAGN)<=0d0.and.X_radio(iAGN)<X_floor
     endif
     if(jet_i)then
        if(ok_blast_agn(iAGN).and.sum(jAGN(iAGN,:)**2)>0d0.and.owner_all(isink)/=1)donor_error=1
     endif
  enddo
  if(.not.all(ieee_is_finite(geometry_all)) .or. any(geometry_all<0d0))donor_error=1
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(donor_error,donor_error_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
  donor_error=donor_error_all
#endif
  if(donor_error/=0)then
     if(myid==1)write(*,*)'AGN donor ownership/geometry rejected before loading'
     call clean_stop
  endif

  ! Shared donors are updated sequentially; every payload is captured from
  ! the actual pre-withdrawal cell, not a stale snapshot from the AMR pass.
  load_send=0d0
  do iAGN=1,nAGN
     if(reference_call)then
        if(.not.is_jet_ref(iAGN))cycle
     else
        if(EsaveAGN(iAGN)>0d0)cycle
        if(X_radio(iAGN)>=X_floor)cycle
     endif
     if(.not.ok_blast_agn(iAGN).or.ind_blast(iAGN)<=0)cycle
     if(sum(jAGN(iAGN,:)**2)<=0d0)cycle
     donor_row=uold(ind_blast(iAGN),1:nvar)
     if(reference_call)then
        mAGNi=mload_ref(iAGN)
     else
        mAGNi=mloadAGN*dMsmbh(iAGN_myid(iAGN))
     endif
     call agn_withdraw_cell(donor_row,scalar_fields,metal_slot,mAGNi,vol_blast(iAGN), &
          mAGN(iAGN),vloadAGN(iAGN,:),cloadAGN(iAGN,:),cell_ierr,magnetic_energy(uold(ind_blast(iAGN),:)))
     donor_error=max(donor_error,cell_ierr)
     if(cell_ierr/=0)cycle
     uold(ind_blast(iAGN),1:nvar)=donor_row
     call agn_pack_load(mAGN(iAGN),vloadAGN(iAGN,:),cloadAGN(iAGN,:),load_send(:,iAGN_myid(iAGN)))
  enddo
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(donor_error,donor_error_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
  donor_error=donor_error_all
#endif
  if(donor_error/=0)then
     if(myid==1)write(*,*)'AGN donor withdrawal rejected: ',donor_error
     call clean_stop
  endif
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(load_send,load_all,(4+nscalar)*nsink,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#else
  load_all=load_send
#endif
  do iAGN=1,nAGN
     call agn_unpack_load(load_all(:,iAGN_myid(iAGN)),mAGN(iAGN),vloadAGN(iAGN,:),cloadAGN(iAGN,:))
  enddo
  deallocate(bin_head,agn_next,Pind_cell,Pind_grid,Pok,Pvol_gas,Pmass_gas,Ppsy_norm)

  if(verbose)write(*,*)'  +Exiting average_AGN', nAGN

end subroutine average_AGN
!################################################################
!################################################################
!################################################################
!################################################################
subroutine AGN_blast(xAGN,vAGN,dMsmbh_AGN,dMBH_AGN,dMEd_AGN,mAGN,jAGN,ind_blast,vol_gas &
     & ,psy_norm,vol_blast,nAGN,iAGN_myid,ok_blast_agn,EsaveAGN,spinmagAGN,eps_AGN,vloadAGN,nscalar,scalar_fields,metal_slot,cloadAGN, &
     & is_replay_ref,is_jet_ref,EAGN_ref)
  use pm_commons
  use amr_commons
  use hydro_commons
  use cooling_module, ONLY: XH=>X, rhoc, mH
  use agn_feedback_deposition, only: agn_deposit_material, agn_jet_delta, agn_eddington_ratio, agn_jet_geometry, agn_legacy_energy, &
       agn_reference_jet_speed_ok
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  !------------------------------------------------------------------------
  ! This routine do the AGN energy inupt
  ! Jet case: do a kinetic jet solution as in Dubois et al. (2010)
  ! by depositing mass, momentum and energy into a small cylindre around the BH
  ! Thermal case: do a thermal energy input as in Teyssier et al. (2010)
  ! by depositing internal energy into small bubble
  ! Yohan Dubois, December 15th, 2010
  !------------------------------------------------------------------------
  integer::ilevel,j,iAGN,nAGN,ind,ix,iy,iz,ngrid
  integer::i,nx_loc,igrid,info,ncache,nscalar,metal_slot
  integer::scalar_fields(nscalar)
  real(dp)::cloadAGN(nAGN,nscalar),weights(2),axis(3),psy_norm(nAGN,2)
  logical::jet_fallback(nAGN)
  real(dp)::x,y,z,dx,dxx,dyy,dzz,dr_AGN,d,u,v,w,ek,u_r,d_gas,dT
  real(dp)::scale,dx_min,dx_loc,vol_loc,rmax2,rmax,x_half,y_half,z_half,x_box,y_box,z_box
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v,scale_m
  real(dp),dimension(1:3)::xbound,skip_loc
  real(dp),dimension(1:twotondim,1:3)::xc
  real(dp),dimension(1:nAGN)::mAGN,p_gas,vol_gas,uBlast,vol_blast
  real(dp),dimension(1:nAGN)::EAGN,X_radio,dMsmbh_AGN,dMBH_AGN,dMEd_AGN,spinmagAGN,eps_AGN

  real(dp),dimension(1:nAGN)::EsaveAGN
  real(dp), target, allocatable, dimension(:,:):: PEsaveAGN
  real(dp), pointer,  dimension(:):: TEsaveAGN

  real(dp),dimension(1:nAGN,1:3)::xAGN,vAGN,jAGN,vloadAGN
  integer ,dimension(1:nAGN)::ind_blast,iAGN_myid
  logical ,dimension(1:nAGN)::ok_blast_agn,ok_save
  logical, optional, intent(in) :: is_replay_ref(:),is_jet_ref(:)
  real(dp), optional, intent(in) :: EAGN_ref(:)
  logical :: reference_call
  logical,dimension(1:nAGN)::jet_event
#ifndef _OPENMP
  logical ,dimension(1:nvector),save::ok
  integer,dimension(1:nvector),save::ind_grid,ind_cell
#else
  logical ,target, allocatable::Pok(:,:)
  integer,target, allocatable::Pind_grid(:,:),Pind_cell(:,:)
  logical, pointer:: ok(:)
  integer,pointer::ind_grid(:),ind_cell(:)
  common /omp_a_b/ ok, ind_grid, ind_cell, TEsaveAGN
!$omp threadprivate(/omp_a_b/)
  integer mythread, nthreads,nwork,icount,jcount
  common /omp_threads_agn_blast/ mythread
!$omp threadprivate(/omp_threads_agn_blast/)
#endif
  real(dp)::jtot,j_x,j_y,j_z,drjet,dzjet,psy,nCOM,T2_1,T2_2,ekk,eint,vm_,dr_cell,T2,etot
  real(dp)::eint1,ekkold,T2maxAGNz,epsilon_r,ZZ1,ZZ2,onethird,r_lso
  integer::idim,isink,cell_ierr,deposition_error,deposition_error_all
  real(dp)::dm_cell,dp_cell(3),de_cell,deferred_cell,rho_ref
  integer :: nbin, nbx, nby, nbz, ibx, iby, ibz, jbx, jby, jbz
  real(dp) :: inv_bin_size, bin_xmin, bin_ymin, bin_zmin
  integer, allocatable :: bin_head(:,:,:), agn_next(:)
#ifndef WITHOUTMPI
  real(dp),dimension(1:nsink)::EsaveAGN_mpi,EsaveAGN_all
#endif


  if(verbose)write(*,*)' +Entering AGN_blast'
  reference_call=present(is_replay_ref).or.present(is_jet_ref).or.present(EAGN_ref)
  if(reference_call.and..not.(present(is_replay_ref).and.present(is_jet_ref).and.present(EAGN_ref)))then
     if(myid==1)write(*,*)'Incomplete AGN reference blast arguments'
     call clean_stop
  endif
  if(reference_call)then
     if(size(is_replay_ref)/=nAGN.or.size(is_jet_ref)/=nAGN.or.size(EAGN_ref)/=nAGN)then
        if(myid==1)write(*,*)'AGN reference event arrays have inconsistent size'
        call clean_stop
     endif
  endif

#ifdef _OPENMP
!$omp parallel shared(nthreads)
  mythread = omp_get_thread_num()
  if(mythread.eq.0) nthreads = omp_get_num_threads()
!$omp end parallel
  allocate(Pind_grid(1:nvector,0:nthreads-1), Pind_cell(1:nvector,0:nthreads-1))
  allocate(Pok(1:nvector,0:nthreads-1))
  allocate(PEsaveAGN(1:nAGN,0:nthreads-1))
!$omp parallel
  ind_grid => Pind_grid(:, mythread)
  ind_cell => Pind_cell(:, mythread)
  ok => Pok(:, mythread)
  TEsaveAGN=>PEsaveAGN(:, mythread)

!$omp end parallel
#endif

  onethird=1d0/3d0
  ! Mesh spacing in that level
  xbound(1:3)=(/dble(nx),dble(ny),dble(nz)/)
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  skip_loc(1)=dble(icoarse_min)
  skip_loc(2)=dble(jcoarse_min)
  skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_min=scale*0.5D0**nlevelmax
  x_half=scale*xbound(1)/2.0; y_half=scale*xbound(2)/2.0; z_half=scale*xbound(3)/2.0
  x_box =scale*xbound(1); y_box =scale*xbound(2); z_box =scale*xbound(3)

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)
  scale_m=scale_d*scale_l**3d0
  nCOM = 1d-1*omega_b*rhoc/aexp**3*XH/mH/scale_nH
  T2maxAGNz=T2maxAGN*aexp

  ! Maximum radius of the ejecta
  rmax=MAX(1d0*dx_min*scale_l/aexp,rAGN*3.08d21)
  rmax=rmax/scale_l
  rmax2=rmax*rmax

  ! Build spatial bins for AGN
  if(ordering=='ksection') then
     ! Local domain binning: cover domain + rmax halo
     bin_xmin = bisec_cpubox_min(myid,1) - rmax
     bin_ymin = bisec_cpubox_min(myid,2) - rmax
     bin_zmin = bisec_cpubox_min(myid,3) - rmax
     inv_bin_size = 1.0d0 / (3.0d0 * rmax)  ! bin_size ~ 3*rmax
     nbx = max(1, int((bisec_cpubox_max(myid,1) - bisec_cpubox_min(myid,1) + 2*rmax) * inv_bin_size) + 1)
     nby = max(1, int((bisec_cpubox_max(myid,2) - bisec_cpubox_min(myid,2) + 2*rmax) * inv_bin_size) + 1)
     nbz = max(1, int((bisec_cpubox_max(myid,3) - bisec_cpubox_min(myid,3) + 2*rmax) * inv_bin_size) + 1)
     allocate(bin_head(nbx,nby,nbz), agn_next(max(1,nAGN)))
     bin_head=0; agn_next=0
     do iAGN=1,nAGN
        if(xAGN(iAGN,1) >= bin_xmin .and. xAGN(iAGN,1) < bisec_cpubox_max(myid,1)+rmax .and. &
           xAGN(iAGN,2) >= bin_ymin .and. xAGN(iAGN,2) < bisec_cpubox_max(myid,2)+rmax .and. &
           xAGN(iAGN,3) >= bin_zmin .and. xAGN(iAGN,3) < bisec_cpubox_max(myid,3)+rmax) then
           ibx = max(1, min(nbx, int((xAGN(iAGN,1)-bin_xmin)*inv_bin_size)+1))
           iby = max(1, min(nby, int((xAGN(iAGN,2)-bin_ymin)*inv_bin_size)+1))
           ibz = max(1, min(nbz, int((xAGN(iAGN,3)-bin_zmin)*inv_bin_size)+1))
           agn_next(iAGN) = bin_head(ibx,iby,ibz)
           bin_head(ibx,iby,ibz) = iAGN
        end if
     end do
     nbin = max(nbx, nby, nbz)
  else
     bin_xmin = 0.0d0; bin_ymin = 0.0d0; bin_zmin = 0.0d0
     nbin = max(1, min(128, int(boxlen/rmax)))
     nbx = nbin; nby = nbin; nbz = nbin
     inv_bin_size = dble(nbin) / boxlen
     allocate(bin_head(nbin,nbin,nbin), agn_next(max(1,nAGN)))
     bin_head=0; agn_next=0
     do iAGN=1,nAGN
        ibx=max(1,min(nbin,int(xAGN(iAGN,1)*inv_bin_size)+1))
        iby=max(1,min(nbin,int(xAGN(iAGN,2)*inv_bin_size)+1))
        ibz=max(1,min(nbin,int(xAGN(iAGN,3)*inv_bin_size)+1))
        agn_next(iAGN)=bin_head(ibx,iby,ibz)
        bin_head(ibx,iby,ibz)=iAGN
     end do
  end if

!!$omp parallel do private(iAGN)
  do iAGN=1,nAGN
     X_radio(iAGN)=agn_eddington_ratio(dMBH_AGN(iAGN),dMEd_AGN(iAGN))
  enddo

  uBlast=0d0
  EAGN=0d0
  p_gas=0d0
  ok_save=.false.
  jet_fallback=.false.
  deposition_error=0
  do iAGN=1,nAGN
     if(reference_call)then
        ok_save(iAGN)=is_replay_ref(iAGN)
        if(ok_save(iAGN).or.ok_blast_agn(iAGN))EAGN(iAGN)=EAGN_ref(iAGN)
     else if(EsaveAGN(iAGN).gt.0d0)then
        ok_save(iAGN)=.true.
        EAGN(iAGN)=EsaveAGN(iAGN)
     else if(ok_blast_agn(iAGN))then
        epsilon_r=0.1d0
        if(spin_bh) epsilon_r=eps_AGN(iAGN)
        EAGN(iAGN)=agn_legacy_energy(X_radio(iAGN)<X_floor,epsilon_r,spinmagAGN(iAGN),mad_jet, &
             dMsmbh_AGN(iAGN),eAGN_K,eAGN_T,scale_v)
     endif
     if (.not. ieee_is_finite(EAGN(iAGN)) .or. EAGN(iAGN)<0d0) then
        deposition_error=1
        cycle
     end if
     if(reference_call)then
        jet_event(iAGN)=is_jet_ref(iAGN).and..not.ok_save(iAGN)
     else
        jet_event(iAGN)=.not.ok_save(iAGN).and.X_radio(iAGN)<X_floor
     endif
     jet_fallback(iAGN)=.not.ok_save(iAGN) .and. ok_blast_agn(iAGN) .and. &
          jet_event(iAGN) .and. sum(jAGN(iAGN,:)**2)>0d0 .and. any(psy_norm(iAGN,:)<=0d0)
     ! No division by zero in the single-cell fallback. Thermal/saved
     ! vol_gas is a mass; resolved jet vol_gas is a geometrical volume.
     if (vol_gas(iAGN)>0d0) then
        p_gas(iAGN)=EAGN(iAGN)/vol_gas(iAGN)
        if (.not.ok_save(iAGN) .and. jet_event(iAGN) .and. &
             mAGN(iAGN)>0d0 .and. all(psy_norm(iAGN,:)>0d0)) then
           ! One total loaded mass, hence E_kin = m_load*v_jet^2/2.
           if(reference_call.and..not.agn_reference_jet_speed_ok(EAGN(iAGN),mAGN(iAGN),f_ekAGN,scale_v))then
              deposition_error=1
              cycle
           endif
           uBlast(iAGN)=sqrt(2d0*f_ekAGN*EAGN(iAGN)/mAGN(iAGN))
           p_gas(iAGN)=(1d0-f_ekAGN)*EAGN(iAGN)/vol_gas(iAGN)
        endif
     endif
  end do
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(deposition_error,deposition_error_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
  deposition_error=deposition_error_all
#endif
  if (deposition_error/=0) then
     if (myid==1) write(*,*) 'Invalid AGN injected energy'
     call clean_stop
  end if
  EsaveAGN=0d0
  PEsaveAGN=0d0

  ! Loop over levels
  do ilevel=levelmin,nlevelmax
     ! Computing local volume (important for averaging hydro quantities)
     dx=0.5D0**ilevel
     dx_loc=dx*scale
     vol_loc=dx_loc**ndim
     ! Cells center position relative to grid center position
     do ind=1,twotondim
        iz=(ind-1)/4
        iy=(ind-1-4*iz)/2
        ix=(ind-1-2*iy-4*iz)
        xc(ind,1)=(dble(ix)-0.5D0)*dx
        xc(ind,2)=(dble(iy)-0.5D0)*dx
        xc(ind,3)=(dble(iz)-0.5D0)*dx
     end do
!###############################################################################################
!    uold(ind_cell(i)) is thread-safe.
!    EsaveAGN(iAGN) is thread-unsafe and, therefore, needs to have additional thread dimension.
!###############################################################################################
     ! Loop over grids
     ncache=active(ilevel)%ngrid
!$omp parallel do private(igrid,ngrid,i,ind,x,y,z,iAGN,dxx,dyy,dzz,&
!$omp               dr_AGN,jtot,weights,axis,&
!$omp               ibx,iby,ibz,jbx,jby,jbz,dm_cell,dp_cell,de_cell,deferred_cell,cell_ierr,rho_ref) &
!$omp               reduction(max:deposition_error) schedule(dynamic)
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

           ! Flag leaf cells
           do i=1,ngrid
              ok(i)=son(ind_cell(i))==0
           end do

           do i=1,ngrid
              if(ok(i))then
                 ! Get gas cell position
                 x=(xg(ind_grid(i),1)+xc(ind,1)-skip_loc(1))*scale
                 y=(xg(ind_grid(i),2)+xc(ind,2)-skip_loc(2))*scale
                 z=(xg(ind_grid(i),3)+xc(ind,3)-skip_loc(3))*scale

                 ! Find cell's spatial bin
                 ibx=max(1,min(nbx,int((x-bin_xmin)*inv_bin_size)+1))
                 iby=max(1,min(nby,int((y-bin_ymin)*inv_bin_size)+1))
                 ibz=max(1,min(nbz,int((z-bin_zmin)*inv_bin_size)+1))
                 ! Restore the density measure used by average_AGN. All
                 ! donor withdrawals are complete; no receiver in this cell
                 ! has been deposited yet. Include shared/fallback donors.
                 rho_ref=uold(ind_cell(i),1)
                 do jbz=max(1,ibz-1),min(nbz,ibz+1)
                 do jby=max(1,iby-1),min(nby,iby+1)
                 do jbx=max(1,ibx-1),min(nbx,ibx+1)
                    iAGN=bin_head(jbx,jby,jbz)
                    do while(iAGN>0)
                       if(ind_blast(iAGN)==ind_cell(i))rho_ref=rho_ref+mAGN(iAGN)/vol_loc
                       iAGN=agn_next(iAGN)
                    enddo
                 enddo
                 enddo
                 enddo
                 ! Loop over 27 neighbor bins
                 do jbz=max(1,ibz-1),min(nbz,ibz+1)
                 do jby=max(1,iby-1),min(nby,iby+1)
                 do jbx=max(1,ibx-1),min(nbx,ibx+1)
                    iAGN=bin_head(jbx,jby,jbz)
                    do while(iAGN > 0)

                    dxx=x-xAGN(iAGN,1)
                    dyy=y-xAGN(iAGN,2)
                    dzz=z-xAGN(iAGN,3)
                    dr_AGN=dxx*dxx+dyy*dyy+dzz*dzz

                    dm_cell=0d0; dp_cell=0d0; de_cell=0d0
                    deferred_cell=0d0; cell_ierr=0
                    if(jet_fallback(iAGN))then
                       ! Whole event goes to the donor fallback, never half a jet.
                    else if(ok_save(iAGN))then
                       if(dr_AGN<=rmax2 .and. vol_gas(iAGN)>0d0) &
                            de_cell=p_gas(iAGN)*rho_ref
                    else if(ok_blast_agn(iAGN))then
                       if(jet_event(iAGN))then
                          jtot=sqrt(sum(jAGN(iAGN,:)**2))
                          if(jtot>0d0)then
                             call agn_jet_geometry([dxx,dyy,dzz],jAGN(iAGN,:),rmax,weights,axis)
                             if(any(weights>0d0) .and. all(psy_norm(iAGN,:)>0d0))then
                                call agn_jet_delta(mAGN(iAGN),weights,psy_norm(iAGN,:),vloadAGN(iAGN,:), &
                                     axis,uBlast(iAGN),dm_cell,dp_cell,de_cell)
                                de_cell=de_cell+p_gas(iAGN)
                             endif
                          else
                             ! No directed jet/no loaded mass: all EAGN is thermal.
                             if(dr_AGN<=rmax2 .and. vol_gas(iAGN)>0d0) de_cell=p_gas(iAGN)
                          endif
                       else
                          if(dr_AGN<=rmax2 .and. vol_gas(iAGN)>0d0) &
                               de_cell=p_gas(iAGN)*rho_ref
                       endif
                    endif
                    if(dm_cell>0d0 .or. de_cell/=0d0)then
                       call deposit_agn_cell(ind_cell(i),dm_cell,dp_cell,de_cell,vol_loc, &
                            cloadAGN(iAGN,:),deferred_cell,cell_ierr,[x,y,z])
                       TEsaveAGN(iAGN)=TEsaveAGN(iAGN)+deferred_cell
                       deposition_error=max(deposition_error,cell_ierr)
                    endif
                    !End of ok_blast_agn

                    iAGN=agn_next(iAGN)
                    end do ! while
                 end do ! jbx
                 end do ! jby
                 end do ! jbz
              endif
           end do
        end do
        ! End loop over cells
     end do
     ! End loop over grids
  end do
  ! End loop over levels

  deallocate(bin_head, agn_next)

  do iAGN=1, nAGN
     EsaveAGN(iAGN) = sum(PEsaveAGN(iAGN,0:nthreads-1))
  enddo

  ! Fallbacks can share a donor cell: keep this short loop serial.
  do iAGN=1,nAGN
     if(ind_blast(iAGN)<=0)cycle
     if(vol_gas(iAGN)>0d0 .and. .not.jet_fallback(iAGN))cycle
     if(.not.ok_save(iAGN) .and. .not.ok_blast_agn(iAGN)) cycle
     if(vol_blast(iAGN)<=0d0)then
        deposition_error=1
        cycle
     endif
     dm_cell=0d0; dp_cell=0d0
     de_cell=EAGN(iAGN)/vol_blast(iAGN)
     if(.not.ok_save(iAGN) .and. jet_event(iAGN))then
        dm_cell=mAGN(iAGN)/vol_blast(iAGN)
        dp_cell=dm_cell*vloadAGN(iAGN,:)
        de_cell=de_cell+0.5d0*dm_cell*sum(vloadAGN(iAGN,:)**2)
     endif
     call deposit_agn_cell(ind_blast(iAGN),dm_cell,dp_cell,de_cell,vol_blast(iAGN), &
          cloadAGN(iAGN,:),deferred_cell,cell_ierr)
     EsaveAGN(iAGN)=EsaveAGN(iAGN)+deferred_cell
     deposition_error=max(deposition_error,cell_ierr)
  end do
  if (.not.all(ieee_is_finite(EsaveAGN))) deposition_error=1
#ifndef WITHOUTMPI
  call MPI_ALLREDUCE(deposition_error,deposition_error_all,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
  deposition_error=deposition_error_all
#endif
  if (deposition_error/=0) then
     if(myid==1)write(*,*) 'AGN cell deposition rejected: code ',deposition_error, &
          ' (1=source/budget, 2=invalid incoming gas)'
     call clean_stop
  end if
#ifdef _OPENMP
  deallocate(Pind_grid, Pind_cell, Pok, PEsaveAGN)
#endif

  if(verbose)write(*,*)' +Exiting AGN_blast', nAGN

contains

  subroutine deposit_agn_cell(cell,drho,dmomentum,denergy,volume,fractions,deferred,ierr,direct_position)
    real(dp), intent(in), optional :: direct_position(3)
    integer, intent(in) :: cell
    real(dp), intent(in) :: drho,dmomentum(3),denergy,volume,fractions(nscalar)
    real(dp), intent(out) :: deferred
    integer, intent(out) :: ierr
    real(dp) :: row(nvar), before_row(nvar)
    character(len=8) :: accounting_switch
    integer :: accounting_status, diagnostic_grid, diagnostic_child
    real(dp) :: diagnostic_width, diagnostic_position(3), diagnostic_offset(3)

    row=uold(cell,1:nvar)
    before_row=row
    call agn_deposit_material(row,scalar_fields,metal_slot,fractions,drho,dmomentum,denergy, &
         volume,gamma,scale_T2,T2maxAGNz,deferred,ierr,magnetic_energy(uold(cell,:)))
    if(ierr==0)then
       uold(cell,1:nvar)=row
       accounting_switch=''
       call get_environment_variable('RAR_AGN_COMMIT_LEDGER',accounting_switch,status=accounting_status)
       if(accounting_status==0 .and. trim(accounting_switch)=='1')then
          diagnostic_grid=IGRID_OF(cell)
          diagnostic_child=ICHILD_OF(cell)-1
          diagnostic_width=volume**(1d0/ndim)
          diagnostic_offset=[real(mod(diagnostic_child,2),dp)-0.5d0, &
               real(mod(diagnostic_child/2,2),dp)-0.5d0,real(diagnostic_child/4,dp)-0.5d0]
          diagnostic_position=(xg(diagnostic_grid,1:3)-skip_loc)*scale+ &
               diagnostic_offset*diagnostic_width
!$omp critical(rar_agn_commit_output)
          if(present(direct_position))then
             write(*,*) 'RAR_AGN_COORD_CHECK_V1',myid,cell,aexp,diagnostic_position,direct_position
          endif
          write(*,*) 'RAR_AGN_COMMIT_V1',myid,cell,volume, &
               drho*volume,dmomentum*volume,denergy*volume,deferred,(row-before_row)*volume
          write(*,*) 'RAR_AGN_LOCATION_V1',myid,cell,aexp,diagnostic_position, &
               volume,before_row(1:5),drho*volume,dmomentum*volume,denergy*volume,deferred, &
               (row(1:5)-before_row(1:5))*volume
!$omp end critical(rar_agn_commit_output)
       endif
    endif
  end subroutine deposit_agn_cell
end subroutine AGN_blast
!################################################################
!################################################################
!################################################################
!################################################################
subroutine getAGNonmyid(isink_myid,nsink_myid)
  use amr_commons
  use pm_commons
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  !------------------------------------------------------------------------
  ! This routine check which BHs stand in the cpu myid
  ! Yohan Dubois, December 15th, 2010
  !------------------------------------------------------------------------
  integer,dimension(1:nsink)::isink_myid
  integer::nsink_myid,ii,info
  integer,dimension(1:8)::idom,jdom,kdom,cpu_min,cpu_max
  integer::lmin,isink,nx_loc,ilevel,lmax,bit_length,maxdom,icpu
  integer::imin,jmin,kmin,imax,jmax,kmax,ndom,impi,i,j,k,ncpu_read
  integer,dimension(1:ncpu)::cpu_list
  logical,dimension(1:ncpu)::cpu_read
  real(dp)::scale,dx,dx_min,drsink
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(dp),dimension(1:3)::skip_loc
  real(dp)::xxmin,yymin,zzmin,xxmax,yymax,zzmax,dmax
  real(qdp),dimension(1:8)::bounding_min,bounding_max
  real(qdp)::dkey,order_min,oneqdp=1.0

  ! Mesh spacing in that level
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  skip_loc(1)=dble(icoarse_min)
  skip_loc(2)=dble(jcoarse_min)
  skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_min=scale*0.5D0**nlevelmax

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

  ! Maximum radius of the ejecta
  drsink=2d0*MAX(1d0*dx_min*scale_l/aexp,rAGN*3.08d21)
  drsink=drsink/scale_l
  !-----------------------
  ! Map parameters
  !-----------------------
  lmax=nlevelmax
  isink_myid=0
  ii=0
  do isink=1,nsink
     cpu_read=.false.
     ! Compute boundaries for the sink cube of influence
     xxmin=(xsink(isink,1)-drsink)/scale ; xxmax=(xsink(isink,1)+drsink)/scale
     yymin=(xsink(isink,2)-drsink)/scale ; yymax=(xsink(isink,2)+drsink)/scale
     zzmin=(xsink(isink,3)-drsink)/scale ; zzmax=(xsink(isink,3)+drsink)/scale

     if(TRIM(ordering).eq.'hilbert')then

           dmax=max(xxmax-xxmin,yymax-yymin,zzmax-zzmin)
           do ilevel=1,lmax
              dx=0.5d0**ilevel
              if(dx.lt.dmax)exit
           end do
           lmin=ilevel
           bit_length=lmin-1
           maxdom=2**bit_length
           imin=0; imax=0; jmin=0; jmax=0; kmin=0; kmax=0
           if(bit_length>0)then
              imin=int(xxmin*dble(maxdom))
              imax=imin+1
              jmin=int(yymin*dble(maxdom))
              jmax=jmin+1
              kmin=int(zzmin*dble(maxdom))
              kmax=kmin+1
           endif

           !dkey=(dble(2**(nlevelmax+1)/dble(maxdom)))**ndim
           dkey=(real(2**(nlevelmax+1),kind=qdp)/real(maxdom,kind=qdp))**ndim
           ndom=1
           if(bit_length>0)ndom=8
           idom(1)=imin; idom(2)=imax
           idom(3)=imin; idom(4)=imax
           idom(5)=imin; idom(6)=imax
           idom(7)=imin; idom(8)=imax
           jdom(1)=jmin; jdom(2)=jmin
           jdom(3)=jmax; jdom(4)=jmax
           jdom(5)=jmin; jdom(6)=jmin
           jdom(7)=jmax; jdom(8)=jmax
           kdom(1)=kmin; kdom(2)=kmin
           kdom(3)=kmin; kdom(4)=kmin
           kdom(5)=kmax; kdom(6)=kmax
           kdom(7)=kmax; kdom(8)=kmax

           do i=1,ndom
              if(bit_length>0)then
                 call hilbert3d(idom(i),jdom(i),kdom(i),order_min,bit_length,1)
              else
                 order_min=0.0d0
              endif
              bounding_min(i)=(order_min)*dkey
              bounding_max(i)=(order_min+oneqdp)*dkey
           end do

           cpu_min=0; cpu_max=0
           do impi=1,ncpu
              do i=1,ndom
                 if (   bound_key(impi-1).le.bounding_min(i).and.&
                 & bound_key(impi  ).gt.bounding_min(i))then
                     cpu_min(i)=impi
                 endif
                if (   bound_key(impi-1).lt.bounding_max(i).and.&
                 & bound_key(impi  ).ge.bounding_max(i))then
                     cpu_max(i)=impi
                endif
              end do
           end do

           ncpu_read=0
           do i=1,ndom
              do j=cpu_min(i),cpu_max(i)
                 if(.not. cpu_read(j))then
                    ncpu_read=ncpu_read+1
                    cpu_list(ncpu_read)=j
                    cpu_read(j)=.true.
                 endif
              enddo
           enddo
     else
           ncpu_read=ncpu
           do j=1,ncpu
              cpu_list(j)=j
           end do
     end  if

     ! Create the index array for sinks in processor myid
     do k=1,ncpu_read
      icpu=cpu_list(k)
      if(icpu==myid)then
         ii=ii+1
         isink_myid(ii)=isink
      endif
     enddo

  enddo

  ! Number of sinks in processor myid
  nsink_myid=ii

end subroutine getAGNonmyid
!################################################################
!################################################################
!################################################################
!################################################################
subroutine kjhan_getAGNonmyid(isink_myid,nsink_myid)
  use amr_commons
  use pm_commons
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  !------------------------------------------------------------------------
  ! This routine check which BHs stand in the cpu myid
  ! Yohan Dubois, December 15th, 2010
  !------------------------------------------------------------------------
  integer,dimension(1:nsink)::isink_myid
  integer::nsink_myid,ii,info
  integer,dimension(1:8)::idom,jdom,kdom,cpu_min,cpu_max
  integer::lmin,isink,nx_loc,ilevel,lmax,bit_length,maxdom,icpu
  integer::imin,jmin,kmin,imax,jmax,kmax,ndom,impi,i,j,k,ncpu_read
  integer,dimension(1:ncpu)::cpu_list
  logical,dimension(1:ncpu)::cpu_read
  real(dp)::scale,dx,dx_min,drsink
  real(dp)::scale_nH,scale_T2,scale_l,scale_d,scale_t,scale_v
  real(dp),dimension(1:3)::skip_loc
  real(dp)::xxmin,yymin,zzmin,xxmax,yymax,zzmax,dmax
  real(qdp),dimension(1:8)::bounding_min,bounding_max
  real(qdp)::dkey,order_min,oneqdp=1.0

  ! Mesh spacing in that level
  nx_loc=(icoarse_max-icoarse_min+1)
  skip_loc=(/0.0d0,0.0d0,0.0d0/)
  skip_loc(1)=dble(icoarse_min)
  skip_loc(2)=dble(jcoarse_min)
  skip_loc(3)=dble(kcoarse_min)
  scale=boxlen/dble(nx_loc)
  dx_min=scale*0.5D0**nlevelmax

  ! Conversion factor from user units to cgs units
  call units(scale_l,scale_t,scale_d,scale_v,scale_nH,scale_T2)

  ! Maximum radius of the ejecta
  drsink=2d0*MAX(1d0*dx_min*scale_l/aexp,rAGN*3.08d21)
  drsink=drsink/scale_l
  !-----------------------
  ! Map parameters
  !-----------------------
  lmax=nlevelmax
  isink_myid=0
  ii=0
!$omp parallel do private(isink,cpu_read,xxmin,xxmax,yymin,yymax,zzmin,zzmax,dmax,dx,lmin,bit_length,maxdom, &
!$omp   imin,imax,jmin,jmax,kmin,kmax,dkey,ndom,idom,jdom,kdom,i,order_min,bounding_min,bounding_max,cpu_min,cpu_max, &
!$omp   impi,ncpu_read,j, cpu_list, icpu)
  do isink=1,nsink
     cpu_read=.false.
     ! Compute boundaries for the sink cube of influence
     xxmin=(xsink(isink,1)-drsink)/scale ; xxmax=(xsink(isink,1)+drsink)/scale
     yymin=(xsink(isink,2)-drsink)/scale ; yymax=(xsink(isink,2)+drsink)/scale
     zzmin=(xsink(isink,3)-drsink)/scale ; zzmax=(xsink(isink,3)+drsink)/scale

     if(TRIM(ordering).eq.'hilbert')then

           dmax=max(xxmax-xxmin,yymax-yymin,zzmax-zzmin)
           do ilevel=1,lmax
              dx=0.5d0**ilevel
              if(dx.lt.dmax)exit
           end do
           lmin=ilevel
           bit_length=lmin-1
           maxdom=2**bit_length
           imin=0; imax=0; jmin=0; jmax=0; kmin=0; kmax=0
           if(bit_length>0)then
              imin=int(xxmin*dble(maxdom))
              imax=imin+1
              jmin=int(yymin*dble(maxdom))
              jmax=jmin+1
              kmin=int(zzmin*dble(maxdom))
              kmax=kmin+1
           endif

           !dkey=(dble(2**(nlevelmax+1)/dble(maxdom)))**ndim
           dkey=(real(2**(nlevelmax+1),kind=qdp)/real(maxdom,kind=qdp))**ndim
           ndom=1
           if(bit_length>0)ndom=8
           idom(1)=imin; idom(2)=imax
           idom(3)=imin; idom(4)=imax
           idom(5)=imin; idom(6)=imax
           idom(7)=imin; idom(8)=imax
           jdom(1)=jmin; jdom(2)=jmin
           jdom(3)=jmax; jdom(4)=jmax
           jdom(5)=jmin; jdom(6)=jmin
           jdom(7)=jmax; jdom(8)=jmax
           kdom(1)=kmin; kdom(2)=kmin
           kdom(3)=kmin; kdom(4)=kmin
           kdom(5)=kmax; kdom(6)=kmax
           kdom(7)=kmax; kdom(8)=kmax

           do i=1,ndom
              if(bit_length>0)then
                 call hilbert3d(idom(i),jdom(i),kdom(i),order_min,bit_length,1)
              else
                 order_min=0.0d0
              endif
              bounding_min(i)=(order_min)*dkey
              bounding_max(i)=(order_min+oneqdp)*dkey
           end do

           cpu_min=0; cpu_max=0
           do impi=1,ncpu
              do i=1,ndom
                 if (   bound_key(impi-1).le.bounding_min(i).and.&
                 & bound_key(impi  ).gt.bounding_min(i))then
                     cpu_min(i)=impi
                 endif
                if (   bound_key(impi-1).lt.bounding_max(i).and.&
                 & bound_key(impi  ).ge.bounding_max(i))then
                     cpu_max(i)=impi
                endif
              end do
           end do

           ncpu_read=0
           do i=1,ndom
              do j=cpu_min(i),cpu_max(i)
                 if(.not. cpu_read(j))then
                    ncpu_read=ncpu_read+1
                    cpu_list(ncpu_read)=j
                    cpu_read(j)=.true.
                 endif
              enddo
           enddo
     else
           ncpu_read=ncpu
           do j=1,ncpu
              cpu_list(j)=j
           end do
     end  if

     ! Create the index array for sinks in processor myid
     do k=1,ncpu_read
      icpu=cpu_list(k)
      if(icpu==myid)then
         isink_myid(isink)=isink
      endif
     enddo

  enddo

  ii = 0
  do isink = 1, nsink
    if(isink_myid(isink) .ne.0) then
       ii = ii + 1
       isink_myid(ii) = isink_myid(isink)
    endif
  enddo

  ! Number of sinks in processor myid
  nsink_myid=ii

end subroutine kjhan_getAGNonmyid
!################################################################
!################################################################
!################################################################
!################################################################
subroutine kjhan_update_sink_position_velocity
  use pm_commons
  use amr_commons
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  !------------------------------------------------------------------------
  ! This routine updates position and velocity of sink particles.
  !------------------------------------------------------------------------
  integer::isink,idim,size_mpi,info,nx_loc
  real(dp)::vdum,ncloud,scale
  real(dp),dimension(1:3)::xbound
  character(len=8)::diagnostic_env
  integer::diagnostic_status,diagnostic_level
  logical::diagnostic_enabled

  ! Mesh spacing in that level
  xbound(1:3)=(/dble(nx),dble(ny),dble(nz)/)
  nx_loc=(icoarse_max-icoarse_min+1)
  scale=boxlen/dble(nx_loc)

  ! Opt-in diagnostics preserve the reduction and position update unchanged.
  diagnostic_env=''
  call get_environment_variable('RAR_SINK_POSITION_LEDGER',diagnostic_env,status=diagnostic_status)
  diagnostic_enabled=diagnostic_status==0.and.trim(diagnostic_env)=='1'
  if(diagnostic_enabled)then
     do isink=1,nsink
        do diagnostic_level=levelmin,nlevelmax
           write(*,*) 'RAR_SINK_STAT_LOCAL_V1',myid,nstep_coarse,aexp,isink,diagnostic_level, &
                xsink(isink,1:ndim),sink_stat(isink,diagnostic_level,1:ndim*2+1)
        enddo
     enddo
  endif

  ! update the sink particle position based on total sink particles
#ifndef WITHOUTMPI
  size_mpi=nsinkmax*(nlevelmax-levelmin+1)*(ndim*2+1)
  call MPI_ALLREDUCE(sink_stat,sink_stat_all,size_mpi,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,info)
#else
  sink_stat_all=sink_stat
#endif
!$omp parallel do private(isink,ncloud,idim,vdum)
  do isink=1,nsink
     ncloud = sum(sink_stat_all(isink,levelmin:nlevelmax,ndim*2+1))
     if(ncloud>1)then
        do idim=1,ndim
           vdum = sum(sink_stat_all(isink,levelmin:nlevelmax,idim))
           xsink(isink,idim)=vdum/ncloud
           if(xsink(isink,idim)>scale*xbound(idim))then
              xsink(isink,idim)=xsink(isink,idim)-scale*xbound(idim)
           endif
           if(xsink(isink,idim)<0.0)then
              xsink(isink,idim)=xsink(isink,idim)+scale*xbound(idim)
           endif
        enddo
        do idim=1,ndim
           vdum = sum(sink_stat_all(isink,levelmin:nlevelmax,idim+ndim))
           vsink(isink,idim)=vdum/ncloud
        enddo
     endif
  enddo

  if(diagnostic_enabled)then
     do isink=1,nsink
        write(*,*) 'RAR_SINK_STAT_GLOBAL_V1',myid,nstep_coarse,aexp,isink, &
             xsink(isink,1:ndim),vsink(isink,1:ndim), &
             sum(sink_stat_all(isink,levelmin:nlevelmax,ndim*2+1))
     enddo
  endif

end subroutine kjhan_update_sink_position_velocity

! This routine is necessary for clump_merger
!################################################################
!################################################################
!################################################################
!################################################################
subroutine true_max(x,y,z,ilevel)
  use amr_commons
  use pm_commons
  use hydro_commons
  use clfind_commons, only:ivar_clump
  use poisson_commons, only:rho
  implicit none
  real(dp)::x,y,z
  integer::ilevel

  !----------------------------------------------------------------------------
  ! Description: This subroutine takes the cell of maximum density and computes
  ! the true maximum by expanding the density around the cell center to second order.
  !----------------------------------------------------------------------------

  integer::k,j,i,nx_loc,counter
  integer,dimension(1:nvector)::cell_index,cell_lev
  real(dp)::det,dx,dx_loc,scale,disp_max
  real(dp),dimension(-1:1,-1:1,-1:1)::cube3
  real(dp),dimension(1:nvector,1:ndim)::xtest
  real(dp),dimension(1:ndim)::gradient,displacement
  real(dp),dimension(1:ndim,1:ndim)::hess,minor

#if NDIM==3

  dx=0.5D0**ilevel
  nx_loc=(icoarse_max-icoarse_min+1)
  scale=boxlen/dble(nx_loc)
  dx_loc=dx*scale

  counter=0
  do i=-1,1
     do j=-1,1
        do k=-1,1
           counter=counter+1
           xtest(counter,1)=x+i*dx_loc
           xtest(counter,2)=y+j*dx_loc
           xtest(counter,3)=z+k*dx_loc
        end do
     end do
  end do

  call get_cell_index(cell_index,cell_lev,xtest,ilevel,counter)

  counter=0
  if(ivar_clump==0)then
     do i=-1,1
        do j=-1,1
           do k=-1,1
              counter=counter+1
              cube3(i,j,k)=rho(cell_index(counter))
           end do
        end do
     end do
  else if(hydro)then
     do i=-1,1
        do j=-1,1
           do k=-1,1
              counter=counter+1
              cube3(i,j,k)=uold(cell_index(counter),1)
           end do
        end do
     end do
  else
     return
  end if

! compute gradient
  gradient(1)=0.5*(cube3(1,0,0)-cube3(-1,0,0))/dx_loc
  gradient(2)=0.5*(cube3(0,1,0)-cube3(0,-1,0))/dx_loc
  gradient(3)=0.5*(cube3(0,0,1)-cube3(0,0,-1))/dx_loc

  if (maxval(abs(gradient(1:3)))==0.)return

  ! compute hessian
  hess(1,1)=(cube3(1,0,0)+cube3(-1,0,0)-2*cube3(0,0,0))/dx_loc**2.
  hess(2,2)=(cube3(0,1,0)+cube3(0,-1,0)-2*cube3(0,0,0))/dx_loc**2.
  hess(3,3)=(cube3(0,0,1)+cube3(0,0,-1)-2*cube3(0,0,0))/dx_loc**2.

  hess(1,2)=0.25*(cube3(1,1,0)+cube3(-1,-1,0)-cube3(1,-1,0)-cube3(-1,1,0))/dx_loc**2.
  hess(2,1)=hess(1,2)
  hess(1,3)=0.25*(cube3(1,0,1)+cube3(-1,0,-1)-cube3(1,0,-1)-cube3(-1,0,1))/dx_loc**2.
  hess(3,1)=hess(1,3)
  hess(2,3)=0.25*(cube3(0,1,1)+cube3(0,-1,-1)-cube3(0,1,-1)-cube3(0,-1,1))/dx_loc**2.
  hess(3,2)=hess(2,3)

  !determinant
  det=hess(1,1)*hess(2,2)*hess(3,3)+hess(1,2)*hess(2,3)*hess(3,1)+hess(1,3)*hess(2,1)*hess(3,2) &
       -hess(1,1)*hess(2,3)*hess(3,2)-hess(1,2)*hess(2,1)*hess(3,3)-hess(1,3)*hess(2,2)*hess(3,1)

  !matrix of minors
  minor(1,1)=hess(2,2)*hess(3,3)-hess(2,3)*hess(3,2)
  minor(2,2)=hess(1,1)*hess(3,3)-hess(1,3)*hess(3,1)
  minor(3,3)=hess(1,1)*hess(2,2)-hess(1,2)*hess(2,1)

  minor(1,2)=-1.*(hess(2,1)*hess(3,3)-hess(2,3)*hess(3,1))
  minor(2,1)=minor(1,2)
  minor(1,3)=hess(2,1)*hess(3,2)-hess(2,2)*hess(3,1)
  minor(3,1)=minor(1,3)
  minor(2,3)=-1.*(hess(1,1)*hess(3,2)-hess(1,2)*hess(3,1))
  minor(3,2)=minor(2,3)


  !displacement of the true max from the cell center
  displacement=0.
  do i=1,3
     do j=1,3
        displacement(i)=displacement(i)-minor(i,j)/(det+1.d10*tiny(0.d0))*gradient(j)
     end do
  end do

  !clipping the displacement in order to keep max in the cell
  disp_max=maxval(abs(displacement(1:3)))
  if (disp_max > dx_loc*0.499999)then
     displacement(1)=displacement(1)/disp_max*dx_loc*0.499999
     displacement(2)=displacement(2)/disp_max*dx_loc*0.499999
     displacement(3)=displacement(3)/disp_max*dx_loc*0.499999
  end if

  x=x+displacement(1)
  y=y+displacement(2)
  z=z+displacement(3)

#endif
end subroutine true_max

! Shared layout-only selector: called before either accretion or AGN loading.
subroutine agn_select_scalar_fields(fields,nscalar,metal_slot,ierr)
  use agn_feedback_deposition, only: agn_scalar_map
  use amr_commons
  use poisson_commons, only: qh_zoom_tracer,qh_zoom_slot
  use hydro_commons
#ifdef SNRT_CHIMES
  use dust_mass_physics, only: dust_mass_enabled
#endif
#ifdef PHASE0_STELLAR_ENRICHMENT
  use stellar_enrichment_config, only: use_channel_resolved_feedback, n_stellar_elements
#endif
  implicit none
  integer,intent(out)::fields(nvar),nscalar,metal_slot,ierr
  integer::nelements,reserved_fields(4),material_fields(166),nmaterial,i
  nelements=nelt
#ifdef PHASE0_STELLAR_ENRICHMENT
  if(use_channel_resolved_feedback())nelements=n_stellar_elements
#endif
  metal_slot=merge(1,0,metal)
  nscalar=metal_slot+max(0,nelements)
  nmaterial=0
#ifdef SNRT_CHIMES
  if(dust_mass_enabled)then
     ! Admission is restricted by read_hydro_params to coadvected C/silicate
     ! kind7 without CR, Fe/PAH, shocks or sink formation. Carry redundant
     ! aggregate/bin/element descriptors and solid thermal energy as densities,
     ! never as extra baryon mass or part of the gas mechanical-energy input.
     nmaterial=165
     material_fields(1:8)=[(idust+i,i=0,7)]
     material_fields(9:165)=[(ichimes+i,i=0,156)]
  endif
#endif
  ! The composite zoom advects a level tag even with the birth mask off.
  ! Its layout is checked at initialization. Reject a conflicting slot here too.
  if(qh_zoom_tracer.and.nvar/=merge(19,qh_zoom_slot,rar_composite_birth))then
     fields=0; nscalar=0; ierr=1
     return
  endif
  if(rar_composite_birth)then
     if(.not.qh_zoom_tracer.or.rar_birth_level<=0.or.nmaterial/=0)then
        fields=0; nscalar=0; ierr=1
        return
     endif
     nmaterial=1
     material_fields(1)=qh_zoom_slot
  endif
  if(rar_birth_level>0.or.qh_zoom_tracer)then
     ! Transport the tracer as a constituent of gas during Bondi accretion
     ! and jet loading/deposition. It adds no mass to the baryon budget.
     nmaterial=nmaterial+1
     material_fields(nmaterial)=nvar
  endif
  nscalar=nscalar+nmaterial
  fields=0; ierr=1
  if(nscalar>nvar)then
     nscalar=0
     return
  endif
  reserved_fields=0
  if(delayed_cooling)reserved_fields(1)=idelay
  if(sf_virial)reserved_fields(2)=ivirial
  if(aton)reserved_fields(3)=ixion
  if(use_sgs)reserved_fields(4)=isgs
  call agn_scalar_map(nvar,merge(imetal,0,metal),ichem,nelements,reserved_fields,fields(1:nscalar),ierr, &
       nhydro+nener,material_fields(:nmaterial))
end subroutine agn_select_scalar_fields

! Opt-in list census to distinguish cloud creation from ownership/traversal loss.
subroutine rar_sink_cloud_census(stage)
  use pm_commons
  use amr_commons
  implicit none
  character(len=*),intent(in)::stage
  character(len=8)::env
  integer::status,lev,cpu,grid,g,part,j,ncloud,duplicates,invalid
  logical,allocatable::seen_grid(:),seen_part(:)
  real(dp)::position_sum(3)
  env=''
  call get_environment_variable('RAR_SINK_POSITION_LEDGER',env,status=status)
  if(status/=0.or.trim(env)/='1')return
  if(.not.sink.or.nsink==0)return
  allocate(seen_grid(size(numbp)),seen_part(size(idp)))
  seen_grid=.false.;seen_part=.false.
  do lev=1,nlevelmax
     do cpu=1,ncpu
        grid=headl(cpu,lev)
        ncloud=0;duplicates=0;invalid=0;position_sum=0d0
        do g=1,numbl(cpu,lev)
           if(grid<1.or.grid>size(numbp))then
              invalid=invalid+1
              exit
           endif
           if(.not.seen_grid(grid))then
              seen_grid(grid)=.true.
              part=headp(grid)
              do j=1,numbp(grid)
                 if(part<1.or.part>size(idp))then
                    invalid=invalid+1
                    exit
                 endif
                 if(ptypep(part)==PTYPE_SINK)then
                    if(seen_part(part))duplicates=duplicates+1
                    seen_part(part)=.true.
                    ncloud=ncloud+1
                    position_sum=position_sum+xp(part,1:3)
                 endif
                 part=nextp(part)
              enddo
           endif
           grid=next(grid)
        enddo
        write(*,*) 'RAR_SINK_CENSUS_V1',trim(stage),myid,nstep_coarse,aexp, &
             lev,cpu,ncloud,duplicates,invalid,position_sum
     enddo
  enddo
  deallocate(seen_grid,seen_part)
end subroutine rar_sink_cloud_census


! Per-rank tree audit. The exact record mode is bounded to small fixtures.
! Summary mode keeps the linked-list checks but writes only an aggregate
! fingerprint and counts, instead of a record for each live particle.
subroutine rar_sink_tree_audit(stage)
  use amr_commons
  use pm_commons
#include "amr_index.h"
  implicit none
#ifndef WITHOUTMPI
  include 'mpif.h'
#endif
  character(len=*),intent(in)::stage
  character(len=8)::env
  character(len=64)::filename
  integer,save::sequence=0
  integer::status,unit,lev,cpu,grid,g,part,j,last,errors,dupgrid,duppart
  integer::listed,free_seen,nfree_errors,info,k,extra_mask
  integer(i8b)::bits(7),extra(5),fingerprint(2),hash_values(13),h
  integer(i8b),parameter::moduli(2)=[2147483647_i8b,2147483629_i8b]
  integer::counts(3),below,remote,outside,nonleaf,wrong_owner,nowner,owner_buffer(nvector),child,axis
  integer::leaf_map_errors,leaf_centre_errors,leaf_map_buffer(nvector),leaf_level_buffer(nvector),leaf_owner_buffer(nvector)
  integer::cell,detail_count,grid_map_errors,grid_map_buffer(nvector)
  integer(i8b)::particle_id_buffer(nvector)
  logical::summary,inside
  real(dp)::owner_position(nvector,ndim),leaf_position(nvector,ndim),dx,scale,skip_loc(3),position(3),centre(3)
  real(dp)::inventory(7)
  logical,allocatable::seen_grid(:),seen_part(:),seen_free(:)
  env=''
  call get_environment_variable('RAR_SINK_TREE_AUDIT',env,status=status)
  if(status/=0)return
  summary=trim(env)=='summary'
  if(.not.summary.and.trim(env)/='1')return
  if(storage_size(xp(1,1))/=64)then
     write(*,*) 'ERROR: RAR_SINK_TREE_AUDIT requires 64-bit particle reals'
#ifndef WITHOUTMPI
     call MPI_ABORT(MPI_COMM_WORLD,2,info)
#endif
     error stop 2
  endif
  if(npartmax>1000000.and..not.summary)then
     write(*,*) 'ERROR: RAR_SINK_TREE_AUDIT is restricted to small fixtures'
#ifndef WITHOUTMPI
     call MPI_ABORT(MPI_COMM_WORLD,2,info)
#endif
     error stop 2
  endif
  if(stage=='before')sequence=sequence+1
  write(filename,'(a,i8.8,a)') 'sink_tree_audit_rank',myid,'.txt'
  if(stage=='base')write(filename,'(a,i8.8,a)') 'base_tree_audit_rank',myid,'.txt'
  open(newunit=unit,file=trim(filename),status='unknown',position='append',action='write',iostat=status)
  if(status/=0)then
#ifndef WITHOUTMPI
     call MPI_ABORT(MPI_COMM_WORLD,2,info)
#endif
     error stop 2
  endif
  allocate(seen_grid(size(numbp)),seen_part(npartmax),seen_free(npartmax))
  seen_grid=.false.;seen_part=.false.;seen_free=.false.
  errors=0;dupgrid=0;duppart=0;listed=0
  fingerprint=0_i8b;counts=0;inventory=0d0
  below=0;remote=0;outside=0;nonleaf=0;wrong_owner=0;nowner=0
  leaf_map_errors=0;leaf_centre_errors=0;grid_map_errors=0;detail_count=0
  scale=boxlen/dble(icoarse_max-icoarse_min+1)
  skip_loc=dble([icoarse_min,jcoarse_min,kcoarse_min])
  do lev=1,nlevelmax
     ! merge_tree_fine has gathered live particles to level 1 but leaves
     ! stale child heads until the subsequent rebuilding reset.
     if(stage=='before'.and.lev>1)cycle
     if(stage=='base'.and.lev/=levelmin)cycle
     dx=0.5d0**lev
     do cpu=1,ncpu
        grid=headl(cpu,lev)
        do g=1,numbl(cpu,lev)
           if(grid<1.or.grid>size(numbp))then
              errors=errors+1
              exit
           endif
           if(seen_grid(grid))then
              dupgrid=dupgrid+1
           else
              seen_grid(grid)=.true.
              part=headp(grid);last=0
              if(numbp(grid)<0)errors=errors+1
              do j=1,numbp(grid)
                 if(part<1.or.part>npartmax)then
                    errors=errors+1
                    exit
                 endif
                 if(seen_part(part))duppart=duppart+1
                 seen_part(part)=.true.
                 if(prevp(part)/=last)errors=errors+1
                 listed=listed+1
                 do k=1,3
                    bits(k)=transfer(xp(part,k),0_i8b)
                    bits(k+3)=transfer(vp(part,k),0_i8b)
                 enddo
                 bits(7)=transfer(mp(part),0_i8b)
                 extra=0_i8b;extra_mask=0
                 if(allocated(tp))then
                    extra(1)=transfer(tp(part),0_i8b);extra_mask=ibset(extra_mask,0)
                 endif
                 if(allocated(zp))then
                    extra(2)=transfer(zp(part),0_i8b);extra_mask=ibset(extra_mask,1)
                 endif
                 if(allocated(tpp))then
                    extra(3)=transfer(tpp(part),0_i8b);extra_mask=ibset(extra_mask,2)
                 endif
                 if(allocated(mp0))then
                    extra(4)=transfer(mp0(part),0_i8b);extra_mask=ibset(extra_mask,3)
                 endif
                 if(allocated(indtab))then
                    extra(5)=transfer(indtab(part),0_i8b);extra_mask=ibset(extra_mask,4)
                 endif
                 if(summary)then
                    ! Two modular nonlinear hashes over identity and the
                    ! non-position state. The square cannot overflow int64
                    ! because both prime moduli are smaller than 2**31.
                    ! Particle positions may be shifted by a periodic image.
                    hash_values=[idp(part),int(ptypep(part),i8b),bits(4:7), &
                         int(levelp(part),i8b),int(extra_mask,i8b),extra]
                    do axis=1,2
                       h=int(axis,i8b)
                       do k=1,size(hash_values)
                          h=modulo(h+modulo(hash_values(k),moduli(axis))+int(k,i8b),moduli(axis))
                          h=modulo(h*h+65599_i8b*h+17_i8b,moduli(axis))
                       enddo
                       fingerprint(axis)=modulo(fingerprint(axis)+h,moduli(axis))
                    enddo
                    if(ptypep(part)==PTYPE_DM)counts(1)=counts(1)+1
                    if(ptypep(part)==PTYPE_STAR)counts(2)=counts(2)+1
                    if(ptypep(part)==PTYPE_SINK)counts(3)=counts(3)+1
                    inventory(1)=inventory(1)+mp(part)
                    inventory(2:4)=inventory(2:4)+mp(part)*vp(part,1:3)
                    inventory(5:7)=inventory(5:7)+mp(part)*modulo(xp(part,1:3),boxlen)
                    if(stage=='base'.and.cpu/=myid)remote=remote+1
                    if(stage=='after')then
                       if(lev<levelmin)below=below+1
                       if(cpu/=myid)remote=remote+1
                       position=xp(part,1:3)/scale+skip_loc
                       inside=all(position>=xg(grid,1:3)-dx).and.all(position<xg(grid,1:3)+dx)
                       nowner=nowner+1
                       owner_position(nowner,1:ndim)=modulo(xp(part,1:ndim),boxlen)
                       particle_id_buffer(nowner)=idp(part)
                       leaf_level_buffer(nowner)=lev
                       ! The oct owner is the map of its father cell; the maps of
                       ! its leaf cells describe ownership of possible child octs.
                       grid_map_buffer(nowner)=-1
                       if(father(grid)>0.and.father(grid)<=size(cpu_map))then
                          if(son(father(grid))==grid)grid_map_buffer(nowner)=cpu_map(father(grid))
                       endif
                       if(inside)then
                          child=1
                          do axis=1,3
                             if(position(axis)>=xg(grid,axis))child=child+2**(axis-1)
                             centre(axis)=xg(grid,axis)+(dble(ibits(child-1,axis-1,1))-0.5d0)*dx
                          enddo
                          cell=ICELL_OF(grid,child)
                          if(son(cell)>0)nonleaf=nonleaf+1
                          leaf_map_buffer(nowner)=cpu_map(cell)
                          leaf_position(nowner,1:ndim)=modulo((centre(1:ndim)-skip_loc(1:ndim))*scale,boxlen)
                       else
                          outside=outside+1
                          leaf_map_buffer(nowner)=-1
                          leaf_position(nowner,1:ndim)=owner_position(nowner,1:ndim)
                       endif
                       if(nowner==nvector)call audit_owners()
                    endif
                 else
                    write(unit,'(a,1x,i0,1x,a,1x,19(i0,1x))') &
                         'P',sequence,trim(stage),lev,cpu,part,idp(part),int(ptypep(part)),bits, &
                         levelp(part),extra_mask,extra
                 endif
                 last=part
                 part=nextp(part)
              enddo
              if(part/=0.or.tailp(grid)/=last)errors=errors+1
           endif
           grid=next(grid)
        enddo
     enddo
  enddo
  if(summary.and.stage=='after'.and.nowner>0)call audit_owners()
  free_seen=0;nfree_errors=0;part=headp_free;last=0
  do j=1,numbp_free
     if(part<1.or.part>npartmax)then
        nfree_errors=nfree_errors+1
        exit
     endif
     if(seen_free(part).or.seen_part(part))nfree_errors=nfree_errors+1
     seen_free(part)=.true.
     free_seen=free_seen+1
     last=part
     part=nextp(part)
  enddo
  ! remove_free advances only the free-list head; prevp of its new head
  ! may legitimately be stale. Forward reachability and overlap are decisive.
  if(part/=0)nfree_errors=nfree_errors+1
  if(numbp_free>0.and.tailp_free/=last)nfree_errors=nfree_errors+1
  write(unit,'(a,1x,i0,1x,a,1x,9(i0,1x))') &
       'S',sequence,trim(stage),myid,npartmax,numbp_free,listed,free_seen,errors,dupgrid,duppart,nfree_errors
  if(summary)write(unit,'(a,1x,i0,1x,a,1x,14(i0,1x),7(es25.16e3,1x))') &
       'A',sequence,trim(stage),myid,fingerprint,counts,below,remote,outside,nonleaf,wrong_owner, &
       leaf_map_errors,leaf_centre_errors,grid_map_errors,inventory
  close(unit)
  deallocate(seen_grid,seen_part,seen_free)
contains
  subroutine audit_owners()
    integer::i
    ! Load balancing places a complete oct according to its father cell.
    ! The maps of unrefined cells are centre-based assignments for potential
    ! future child octs, not the MPI owners of their current parent oct.
    call cmp_cpumap(owner_position,owner_buffer,nowner)
    call cmp_cpumap(leaf_position,leaf_owner_buffer,nowner)
    do i=1,nowner
       if(owner_buffer(i)/=myid)wrong_owner=wrong_owner+1
       if(leaf_map_buffer(i)/=myid)leaf_map_errors=leaf_map_errors+1
       if(leaf_owner_buffer(i)/=leaf_map_buffer(i))leaf_centre_errors=leaf_centre_errors+1
       if(grid_map_buffer(i)/=myid)grid_map_errors=grid_map_errors+1
       if((owner_buffer(i)/=myid.or.leaf_map_buffer(i)/=myid.or. &
            leaf_owner_buffer(i)/=leaf_map_buffer(i).or.grid_map_buffer(i)/=myid).and.detail_count<128)then
          write(unit,'(a,1x,i0,1x,a,1x,7(i0,1x),6(es25.16e3,1x))') &
               'M',sequence,trim(stage),myid,particle_id_buffer(i),leaf_level_buffer(i), &
               owner_buffer(i),leaf_map_buffer(i),leaf_owner_buffer(i),grid_map_buffer(i), &
               owner_position(i,1:ndim),leaf_position(i,1:ndim)
          detail_count=detail_count+1
       endif
    enddo
    nowner=0
  end subroutine audit_owners
end subroutine rar_sink_tree_audit
