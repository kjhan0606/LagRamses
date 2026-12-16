# Read-only Fable review request

Q-GOAL. Does the proposed standard-gravity tree change advance a scalable LCDM–QUMOND galaxy comparison with stellar and AGN feedback, metal enrichment, and cooling, while excluding dust and radiation transport? Identify correctness or scope blockers.

Q-LEAN. What is the smallest set of tests that can validate the proposed change without building a separate benchmark programme?

The detailed [design and observed failure](g434_sink_mpi_plan_2026-12-17.md) use Group 434 job 1766766. Eight MPI ranks carried 75,559,226 CDM particles. In the sink tree rebuild, one rank had 22,704,836 free slots and received 66,264,062 particles at level 1. A single-rank test is in progress and cannot validate MPI. The initial code revision is `dc1f2173e99278085301d8cc63d55900778cd057`.

Candidate. In `create_sink`, keep the current rebuild order on QUMOND paths and on levels at or above `levelmin`. For standard-gravity levels below `levelmin`, change the rebuild order from `make_tree_fine`, `virtual_tree_fine`, `kill_tree_fine` to the order used by `init_tree`, namely `make_tree_fine`, `kill_tree_fine`, `virtual_tree_fine`. No source change has been applied. Examine MPI ownership and collectives, child grids, empty and newly seeded sinks, multiple existing sinks, canonical sink and cloud handling, boundary crossing, merger, mass and momentum conservation, and restart behavior. State explicitly whether the evidence is sufficient to recommend a limited patch. Cite the source lines supporting any objections.

The exact excerpts intended for the external review follow.

## patch/lagRamses/sink_particle.kjhan.f90 lines 1–150

```fortran
   1 !################################################################
   2 !################################################################
   3 !################################################################
   4 !################################################################
   5 subroutine create_sink
   6   use amr_commons
   7   use poisson_commons, only: qh_sink_sources,qh_fresh_sink,qh_seed_window,qh_mpi
   8   use pm_commons
   9   use hydro_commons
  10   use cooling_module, ONLY: XH=>X, rhoc, mH
  11   use omp_lib, only: omp_get_wtime
  12   implicit none
  13 #ifndef WITHOUTMPI
  14   include 'mpif.h'
  15 #endif
  16   !-------------------------------------------------------------------------------
  17   ! Description: This subroutine create sink particle in cells where some density
  18   ! threshold has been crossed. It also removes from the gas the corresponding
  19   ! particle mass. On exit, all fluid variables in the cell are modified.
  20   ! This routine is called only once per coarse step by routine amr_step.
  21   ! Romain Teyssier, October 7th, 2007
  22   !-------------------------------------------------------------------------------
  23   ! local constants
  24   integer::ilevel,ivar,info,icpu,igrid,npartbound,isink,nelvelmax_loc
  25   real(dp)::dx_min,vol_min,dx,dx_temp
  26   integer::nx_loc
  27   real(dp)::t_stage,t_kill_tree,t_rho_star,t_make_sink,t_kill_cloud
  28   real(dp)::t_update_pos,t_merge_sink,t_create_cloud,t_tree_rebuild
  29   real(dp)::t_hydro_sync,t_final_bondi
  30 
  31   t_kill_tree=0d0
  32   t_rho_star=0d0
  33   t_make_sink=0d0
  34   t_kill_cloud=0d0
  35   t_update_pos=0d0
  36   t_merge_sink=0d0
  37   t_create_cloud=0d0
  38   t_tree_rebuild=0d0
  39   t_hydro_sync=0d0
  40   t_final_bondi=0d0
  41 
  42   if(verbose)write(*,*)' Entering create_sink'
  43   ! Remove particles to finer levels
  44   t_stage=omp_get_wtime()
  45   do ilevel=levelmin,nlevelmax
  46      if(qh_mpi.and.qh_sink_sources)call virtual_tree_fine(ilevel)
  47      call kill_tree_fine(ilevel)
  48      if(.not.(qh_mpi.and.qh_sink_sources))call virtual_tree_fine(ilevel)
  49   end do
  50   t_kill_tree=t_kill_tree+omp_get_wtime()-t_stage
  51 
  52   call diag_check_nan('sink_post_killtree')
  53 
  54   ! Star density and formation-site scans are needed only when new sinks
  55   ! may be created. Existing sinks still pass through merge/cloud and
  56   ! Bondi maintenance when create_sinks is false.
  57   t_stage=omp_get_wtime()
  58   if(create_sinks.and.(.not.qh_fresh_sink.or.qh_seed_window))then
  59      do ilevel=levelmin,nlevelmax
  60         call kjhan_get_rho_star(ilevel)
  61      enddo
  62   endif
  63   t_rho_star=t_rho_star+omp_get_wtime()-t_stage
  64 
  65   call diag_check_nan('sink_post_rhostar')
  66 
  67   ! Create new sink particles and gather all particles back to level 1.
  68   t_stage=omp_get_wtime()
  69   if(create_sinks.and.(.not.qh_fresh_sink.or.qh_seed_window))call kjhan_make_sink(nlevelmax)
  70   do ilevel=nlevelmax-1,1,-1
  71      if(create_sinks.and.ilevel>=levelmin.and.(.not.qh_fresh_sink.or.(qh_seed_window.and.nsink==0))) &
  72           call kjhan_make_sink(ilevel)
  73      call merge_tree_fine(ilevel)
  74   end do
  75   t_make_sink=t_make_sink+omp_get_wtime()-t_stage
  76 
  77   call diag_check_nan('sink_post_makesink')
  78 
  79   ! Remove particle clouds around old sinks
  80   t_stage=omp_get_wtime()
  81   call kjhan_kill_cloud(1)
  82   t_kill_cloud=t_kill_cloud+omp_get_wtime()-t_stage
  83 
  84   ! update sink position before merging sinks and creating clouds
  85   t_stage=omp_get_wtime()
  86   ! Native KDK owns physical body coordinates; cloud sampling is not another motion law.
  87   if(.not.qh_sink_sources)call kjhan_update_sink_position_velocity
  88   t_update_pos=t_update_pos+omp_get_wtime()-t_stage
  89 
  90   ! Merge sink using FOF
  91   t_stage=omp_get_wtime()
  92   call merge_sink(1)
  93   t_merge_sink=t_merge_sink+omp_get_wtime()-t_stage
  94 
  95   ! Create new particle clouds
  96   t_stage=omp_get_wtime()
  97   call kjhan_create_cloud(1)
  98   call kjhan_sync_sink_particle_coordinates
  99   t_create_cloud=t_create_cloud+omp_get_wtime()-t_stage
 100 
 101   call rar_sink_cloud_census('before_rebuild')
 102 
 103   ! Scatter particle to the grid
 104   t_stage=omp_get_wtime()
 105   do ilevel=1,nlevelmax
 106      call make_tree_fine(ilevel)
 107      ! Receive migrated parents before descending their particles. Receiving
 108      ! after kill_tree_fine stranded incoming clouds on coarse MPI levels.
 109      call virtual_tree_fine(ilevel)
 110      call kill_tree_fine(ilevel)
 111   end do
 112   t_tree_rebuild=t_tree_rebuild+omp_get_wtime()-t_stage
 113   call rar_sink_cloud_census('after_rebuild')
 114 
 115   ! Tree migration changes local particle slots. The pre-migration map used
 116   ! for coordinate synchronization cannot be used for Bondi sampling.
 117   if(bondi)call kjhan_refresh_canonical_sink_map
 118 
 119   call diag_check_nan('sink_pre_virt')
 120 
 121   ! Update hydro quantities for split cells
 122   if(hydro)then
 123      t_stage=omp_get_wtime()
 124      do ilevel=nlevelmax,levelmin,-1
 125         call upload_fine(ilevel)
 126 #ifdef SOLVERmhd
 127         do ivar=1,nvar+3
 128 #else
 129         do ivar=1,nvar
 130 #endif
 131            call make_virtual_fine_dp(uold(1,ivar),ilevel)
 132         end do
 133         ! Update boundaries
 134         if(simple_boundary)call make_boundary_hydro(ilevel)
 135      end do
 136      t_hydro_sync=t_hydro_sync+omp_get_wtime()-t_stage
 137   end if
 138 
 139   call diag_check_nan('sink_post_virt')
 140 
 141   jsink=0d0
 142   ! Compute Bondi parameters and gather particle
 143   t_stage=omp_get_wtime()
 144   do ilevel=nlevelmax,levelmin,-1
 145      if(bondi)call bondi_hoyle(ilevel)
 146      call merge_tree_fine(ilevel)
 147   end do
 148   if(qh_mpi.and.qh_sink_sources)call virtual_tree_fine(levelmin)
 149   t_final_bondi=t_final_bondi+omp_get_wtime()-t_stage
 150 
```

## patch/lagRamses/particle_tree.kjhan.f90 lines 130–168

```fortran
 130      end do
 131 #endif
 132      ! Compute level 1 grid index
 133      error=.false.
 134      do i=1,npart1
 135         ind_grid(i)=son(1+ix(i)+nx*iy(i)+nxny*iz(i))
 136         if(ind_grid(i)==0)error=.true.
 137      end do
 138      if(error)then
 139         write(*,*)'Error in init_tree'
 140         write(*,*)'Particles appear in unrefined regions'
 141         call clean_stop
 142      end if
 143      ! Add particle to level 1 linked list
 144      call add_list(ind_part,ind_grid,ok,npart1)
 145   end do
 146 
 147   ! destroy and recreate cloud particles to account for changes in sink
 148   ! radius, newly added sinks, etc
 149   do ilevel=levelmin-1,1,-1
 150      call merge_tree_fine(ilevel)
 151   end do
 152 
 153 !  call kill_entire_cloud(1)
 154 
 155 !  call create_cloud_from_sink
 156 
 157   ! Sort particles down to levelmin
 158   do ilevel=1,levelmin-1
 159      call make_tree_fine(ilevel)
 160      call kill_tree_fine(ilevel)
 161      call virtual_tree_fine(ilevel)
 162   end do
 163 
 164 end subroutine init_tree
 165 !################################################################
 166 !################################################################
 167 !################################################################
 168 !################################################################
```

## patch/lagRamses/particle_tree.kjhan.f90 lines 786–896

```fortran
 786 subroutine merge_tree_fine(ilevel)
 787   use pm_commons
 788   use amr_commons
 789 #include "amr_index.h"
 790   implicit none
 791   integer::ilevel
 792   !--------------------------------------------------------------------
 793   ! This routine disconnects all particles contained in children grids
 794   ! and connects them to their parent grid linked list.
 795   !---------------------------------------------------------------
 796   integer::igrid,icpu
 797   integer::i,ind,ncache,ngrid
 798 #ifndef _OPENMP
 799   integer,dimension(1:nvector),save::ind_grid,ind_cell,ind_grid_son
 800   logical,dimension(1:nvector),save::ok
 801 #else
 802   integer, target, allocatable::Pind_grid(:,:),Pind_cell(:,:),Pind_grid_son(:,:)
 803   integer, pointer::ind_grid(:), ind_cell(:), ind_grid_son(:)
 804   logical, target, allocatable::Pok(:,:)
 805   logical, pointer:: ok(:)
 806   common /openmp_m_t_fine/ ind_grid, ind_cell, ind_grid_son, ok
 807 !$omp threadprivate(/openmp_m_t_fine/)
 808   integer:: mythread, nthreads
 809   common /omp_threads/ mythread, nthreads
 810 !$omp threadprivate(/omp_threads/)
 811 #endif
 812 
 813   if(numbtot(1,ilevel)==0)return
 814   if(ilevel==nlevelmax)return
 815   if(verbose)write(*,111)ilevel
 816 
 817 #ifdef _OPENMP
 818 !$omp parallel
 819   mythread = Omp_get_thread_num()
 820   nthreads = Omp_get_num_threads()
 821 !$omp end parallel
 822   allocate(Pind_cell(1:nvector,0:nthreads-1),Pind_grid_son(1:nvector,0:nthreads-1),Pok(1:nvector,0:nthreads-1))
 823   allocate(Pind_grid(1:nvector,0:nthreads-1))
 824 !$omp parallel
 825   ind_grid => Pind_grid(:,mythread)
 826   ind_cell => Pind_cell(:,mythread)
 827   ind_grid_son => Pind_grid_son(:,mythread)
 828   ok => Pok(:,mythread)
 829 !$omp end parallel
 830 #endif
 831 
 832 
 833   ! Loop over cpus
 834   do icpu=1,ncpu
 835      if(icpu==myid)then
 836         ncache=active(ilevel)%ngrid
 837      else
 838         ncache=reception(icpu,ilevel)%ngrid
 839      end if
 840      ! Loop over grids by vector sweeps
 841 !$omp parallel do private(igrid, ngrid, i,ind)
 842      do igrid=1,ncache,nvector
 843         ngrid=MIN(nvector,ncache-igrid+1)
 844         if(icpu==myid)then
 845            do i=1,ngrid
 846               ind_grid(i)=active(ilevel)%igrid(igrid+i-1)
 847            end do
 848         else
 849            do i=1,ngrid
 850               ind_grid(i)=reception(icpu,ilevel)%igrid(igrid+i-1)
 851            end do
 852         end if
 853         ! Loop over children grids
 854         do ind=1,twotondim
 855            do i=1,ngrid
 856               ind_cell(i)=ICELL_OF(ind_grid(i),ind)
 857            end do
 858            do i=1,ngrid
 859               ind_grid_son(i)=son(ind_cell(i))
 860            end do
 861            do i=1,ngrid
 862               ok(i)=ind_grid_son(i)>0
 863            end do
 864            do i=1,ngrid
 865            if(ok(i))then
 866            if(numbp(ind_grid_son(i))>0)then
 867               if(numbp(ind_grid(i))>0)then
 868                  ! Connect son linked list at the tail of father linked list
 869                  nextp(tailp(ind_grid(i)))=headp(ind_grid_son(i))
 870                  prevp(headp(ind_grid_son(i)))=tailp(ind_grid(i))
 871                  numbp(ind_grid(i))=numbp(ind_grid(i))+numbp(ind_grid_son(i))
 872                  tailp(ind_grid(i))=tailp(ind_grid_son(i))
 873               else
 874                  ! Initialize father linked list
 875                  headp(ind_grid(i))=headp(ind_grid_son(i))
 876                  tailp(ind_grid(i))=tailp(ind_grid_son(i))
 877                  numbp(ind_grid(i))=numbp(ind_grid_son(i))
 878               end if
 879 
 880            end if
 881            end if
 882            end do
 883         end do
 884         ! End loop over children
 885      end do
 886      ! End loop over grids
 887   end do
 888   ! End loop over cpus
 889 
 890 111 format('  +Entering merge_tree_fine for level ',I2)
 891 
 892 end subroutine merge_tree_fine
 893 !################################################################
 894 !################################################################
 895 !################################################################
 896 !################################################################
```

## patch/lagRamses/particle_tree.kjhan.f90 lines 1070–1135

```fortran
1070 #ifndef LONGINT
1071         call MPI_ISEND(reception(icpu,ilevel)%fp,buf_count, &
1072              & MPI_INTEGER,icpu-1,&
1073              & tagf,MPI_COMM_WORLD,reqsend(countsend),info)
1074 #else
1075         call MPI_ISEND(reception(icpu,ilevel)%fp,buf_count, &
1076              & MPI_INTEGER8,icpu-1,&
1077              & tagf,MPI_COMM_WORLD,reqsend(countsend),info)
1078 #endif
1079         countsend=countsend+1
1080         call mpi_large_isend_dp(reception(icpu,ilevel)%up,ncache, &
1081              particle_data_width,icpu-1,tagu,MPI_COMM_WORLD, &
1082              reqsend(countsend),info)
1083      end if
1084   end do
1085 
1086   ! Wait for full completion of receives
1087   call MPI_WAITALL(countrecv,reqrecv,statuses,info)
1088 
1089   ! Compute total number of newly created particles
1090   ncache_tot=0
1091   do icpu=1,ncpu
1092      ncache_tot=ncache_tot+emission(icpu,ilevel)%npart
1093   end do
1094 
1095   ! Wait for full completion of sends
1096   call MPI_WAITALL(countsend,reqsend,statuses,info)
1097 
1098   call MPI_ALLREDUCE(numbp_free,numbp_free_tot,1,MPI_INTEGER,MPI_MIN,&
1099        & MPI_COMM_WORLD,info)
1100   ok_free=(numbp_free-ncache_tot)>=0
1101   if(.not. ok_free)then
1102      if(cosmo.and.pic.and.npartmax_auto)then
1103         ! MPI requests are complete above; this is the particle-tree safe point.
1104         call grow_particle_bundle(npartmax-numbp_free+ncache_tot)
1105      else
1106         write(*,*)'No more free memory for particles'
1107         write(*,*)'Increase npartmax'
1108         write(*,*)numbp_free,ncache_tot, ilevel
1109         write(*,*)myid
1110         write(*,*)emission(1:ncpu,ilevel)%npart
1111         write(*,*)'============================'
1112         write(*,*)reception(1:ncpu,ilevel)%npart
1113         call MPI_ABORT(MPI_COMM_WORLD,1,info)
1114      endif
1115   end if
1116 
1117   ! Scatter new particles from communication buffer
1118   do icpu=1,ncpu
1119      ! Loop over particles by vector sweeps
1120      ncache=emission(icpu,ilevel)%npart
1121      do ipart=1,ncache,nvector
1122         npart1=min(nvector,ncache-ipart+1)
1123         do ip=1,npart1
1124            ind_com(ip)=ipart+ip-1
1125         end do
1126         call empty_comm(ind_com,npart1,ilevel,icpu)
1127      end do
1128   end do
1129 
1130   ! Deallocate temporary communication buffers
1131   do icpu=1,ncpu
1132      ncache=emission(icpu,ilevel)%npart
1133      if(ncache>0)then
1134         deallocate(emission(icpu,ilevel)%fp)
1135         deallocate(emission(icpu,ilevel)%up)
```
