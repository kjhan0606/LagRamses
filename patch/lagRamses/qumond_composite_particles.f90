! Physical particle coupling to the native leaf solver.
! A fixed physical cloud is integrated over leaves. The identical weights
! deposit particle mass and gather cell acceleration; no uniform field bridge.
module qumond_composite_particles
  use amr_commons
  use pm_commons
  use qumond_composite, only: composite_mesh_t
  use qumond_composite_clouds, only: mark_cloud_children
  use qumond_composite_clouds, only: native_cloud_map,distributed_cloud_map_t,native_cloud_source_mpi,native_cloud_force_mpi
  use poisson_commons, only: qh_sink_sources,qh_empty_pic,qh_stellar_pic,qh_fresh_sink,qh_mpi, &
       qh_checkpoint_restored,qumond_history_abort
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
#ifndef WITHOUTMPI
  use mpi_mod
#endif
#include "amr_index.h"
  implicit none
  private
  public :: mark_particles_children
  public :: native_particles_source,native_particles_force,native_particles_cached
  public :: native_particles_begin,native_particles_drift,native_particles_finish,native_particles_export
  public :: native_particle_remap
  public :: native_particles_partition_levels,native_particles_merge_levels
  public :: native_stellar_begin,native_stellar_reconcile,native_stellar_identity
  type(distributed_cloud_map_t) :: distributed_clouds
  integer,allocatable :: slots(:),ptr(:),leaf(:),slot_index(:)
  integer(i8b),allocatable :: identities(:)
  integer(kind=1),allocatable :: species(:)
  real(dp),allocatable :: masses(:),weights(:),source_x(:,:),accel(:,:)
  real(dp),allocatable :: start_x(:,:),start_v(:,:),start_a(:,:),half_v(:,:)
  real(dp) :: cloud_width=0d0,domain_width=0d0,displacement_limit=0d0
  integer :: np=0,nweight=0,live_count=0
  logical :: initialized=.false.,step_open=.false.,drifted=.false.,stellar_open=.false.
  integer(i8b) :: next_stellar_identity=0_i8b
  character(len=32) :: source_role=''
contains
  subroutine mark_particles_children(mesh,lev,started)
    type(composite_mesh_t),intent(in) :: mesh
    integer,intent(in) :: lev
    logical,intent(inout) :: started
    if(.not.initialized)call fail('missing cloud map during regrid')
    call mark_cloud_children(mesh,lev,cloud_width,qh_mpi,distributed_clouds,leaf,started)
  end subroutine

  subroutine fail(reason)
    character(len=*),intent(in) :: reason
    write(*,*) 'Native composite particles failed: ',trim(reason)
    call qumond_history_abort()
  end subroutine

  subroutine initialize_roster(mesh,is_mond,canonical)
    type(composite_mesh_t),intent(in) :: mesh
    logical,intent(in) :: is_mond
    logical,intent(in),optional :: canonical
    integer :: lev,g,grid,p,j,count,status,ios,last_level,total_live,global_live
    character(len=128) :: width_env
    real(dp) :: finest_width
    integer(i8b),allocatable :: sorted(:)
    if(.not.allocated(idp).or..not.allocated(xp).or..not.allocated(vp).or..not.allocated(mp)) &
         call fail('particle arrays are not allocated')
    np=npart;live_count=npart
    if(np<0.or.np>size(idp))call fail('invalid live particle count')
    if(allocated(slots))deallocate(slots,identities,species,masses,slot_index,source_x,accel,start_x,start_v,start_a,half_v)
    allocate(slots(np),identities(np),species(np),masses(np),slot_index(size(idp)))
    slot_index=0;count=0;total_live=0
    ! Called after the root kill_tree, before recursion: the level lists
    ! partition the live roster. Free slots and merged child aliases are not
    ! inferred from a default particle species or an array prefix.
    ! create_sink merged all descendants. The first kill_tree_fine(levelmin)
    ! resets only levelmin+1, leaving deeper headers as stale aliases.
    last_level=min(levelmin+1,nlevelmax)
    if(qh_mpi)last_level=nlevelmax
    if(present(canonical))then
       if(canonical)last_level=levelmin
    endif
    do lev=levelmin,last_level
       do g=1,active(lev)%ngrid
          grid=active(lev)%igrid(g);p=headp(grid)
          do j=1,numbp(grid)
             if(p<1.or.p>size(idp))call fail('invalid live linked-list slot')
             if(slot_index(p)/=0.or.total_live>=live_count)call fail('duplicate particle or count mismatch')
             total_live=total_live+1
             if(ptypep(p)==PTYPE_SINK)then
                if(.not.qh_sink_sources.or.idp(p)>=0.or.idp(p)<-nsink)call fail('foreign sink cloud')
                slot_index(p)=-1
             else
                count=count+1;slots(count)=p;slot_index(p)=count
                identities(count)=idp(p);species(count)=ptypep(p);masses(count)=mp(p)
                if(qh_mpi.and.last_level>levelmin)levelp(p)=lev
             endif
             p=nextp(p)
          enddo
          if(p/=0)call fail('particle list exceeds declared length')
       enddo
    enddo
    if(total_live/=live_count)call fail('live tree roster does not match npart')
    if(qh_stellar_pic.and..not.initialized.and..not.qh_checkpoint_restored)then
       if(count/=0)call fail('stellar PIC cannot start with ordinary particles')
       global_live=total_live
#ifndef WITHOUTMPI
       if(qh_mpi.and.qh_sink_sources)then
          call MPI_Allreduce(total_live,global_live,1,MPI_INTEGER,MPI_SUM,MPI_COMM_WORLD,status)
          if(status/=MPI_SUCCESS)call fail('initial sampling cloud count reduction')
       endif
#endif
       if(qh_fresh_sink)then
          if(nsink/=0.or.global_live/=0)call fail('unexpected initial sink cloud')
       else if(qh_sink_sources.and.(nsink<1.or.global_live<nsink))then
          call fail('missing initial sink cloud')
       endif
    endif
    np=count;slots=slots(:np);identities=identities(:np);species=species(:np);masses=masses(:np)
    allocate(source_x(np,3),accel(np,3),start_x(np,3),start_v(np,3),start_a(np,3),half_v(np,3))
    if(any(identities<=0))call fail('nonpositive live particle identity')
    if(any(species/=PTYPE_DM.and.species/=PTYPE_STAR))call fail('unsupported particle species')
    if(qh_stellar_pic.and.qh_checkpoint_restored.and..not.initialized)then
       if(nDM/=0.or.any(species/=PTYPE_STAR))call fail('restored QUMOND roster contains nonstellar sources')
       do p=1,np
          j=slots(p)
          if(.not.ieee_is_finite(mp0(j)).or.mp0(j)<=0d0.or.masses(p)>mp0(j)) &
               call fail('invalid restored initial stellar mass')
          if(tpp(j)==texp.and.indtab(j)==0d0)cycle
          call check_stellar_age(texp,tpp(j),indtab(j))
       enddo
    endif
    allocate(sorted(np));sorted=identities
    if(np>1)call sort_ids(sorted,1,np)
    do j=2,np
       if(sorted(j)==sorted(j-1))call fail('duplicate live particle identity')
    enddo
    if(.not.initialized)then
       source_role=''
       call get_environment_variable('RAR_NATIVE_PARTICLE_ROLE',source_role,status=status)
       if(status/=0.or.len_trim(source_role)==0)then
          source_role='baryon'
          if(any(species==PTYPE_DM))source_role='cdm'
       endif
    endif
    select case(trim(source_role))
    case('baryon')
       if(any(species/=PTYPE_STAR))call fail('baryon role requires stellar particle species')
    case('cdm')
       if(is_mond)call fail('CDM particles are excluded from the QUMOND science source')
    case('diagnostic')
       ! Manufactured gravitating particles; no galaxy-model interpretation.
    case default
       call fail('unknown particle source role')
    end select
    if(.not.initialized)then
       finest_width=minval(mesh%width)
       if(qh_mpi)finest_width=mesh%box*0.5d0**nlevelmax
       cloud_width=mesh%box*0.5d0**levelmin
       width_env=''
       call get_environment_variable('RAR_NATIVE_PARTICLE_CLOUD_WIDTH',width_env,status=status)
       if(status==-1)call fail('particle cloud width setting is truncated')
       if(status==0.and.len_trim(width_env)>0)then
          read(width_env,*,iostat=ios)cloud_width
          if(ios/=0)call fail('invalid particle cloud width setting')
       endif
       if(.not.ieee_is_finite(cloud_width))call fail('nonfinite particle cloud width')
       if(cloud_width<finest_width.or.cloud_width>mesh%box) &
            call fail('particle cloud width must span at least a finest cell and at most the domain')
       domain_width=mesh%box
       displacement_limit=0.5d0*finest_width
    endif
    source_x=-huge(1d0);accel=0d0
    initialized=.true.
    call validate_roster()
    write(*,*) 'RAR_NATIVE_PARTICLE_MODEL_V1',np,trim(source_role),cloud_width, &
         count_species(PTYPE_DM),count_species(PTYPE_STAR)
  end subroutine

  integer function count_species(tag) result(n)
    integer(kind=1),intent(in) :: tag
    n=count(species==tag)
  end function

  recursive subroutine sort_ids(a,lo,hi,order)
    integer(i8b),intent(inout) :: a(:)
    integer,intent(in) :: lo,hi
    integer,intent(inout),optional :: order(:)
    integer :: i,j,itmp
    integer(i8b) :: pivot,tmp
    i=lo;j=hi;pivot=a((lo+hi)/2)
    do
       do while(a(i)<pivot)
          i=i+1
       enddo
       do while(a(j)>pivot)
          j=j-1
       enddo
       if(i>j)exit
       tmp=a(i);a(i)=a(j);a(j)=tmp
       if(present(order))then
          itmp=order(i);order(i)=order(j);order(j)=itmp
       endif
       i=i+1;j=j-1
       if(i>j)exit
    enddo
    if(lo<j)call sort_ids(a,lo,j,order)
    if(i<hi)call sort_ids(a,i,hi,order)
  end subroutine

  subroutine native_stellar_begin(mesh,is_mond)
    type(composite_mesh_t),intent(in) :: mesh
    logical,intent(in) :: is_mond
    if(qh_mpi)then
       ! The previous kick ended on the old rank. Rank ownership now
       ! follows the active leaf lists used by the SSP deposition.
       call initialize_roster(mesh,is_mond)
       source_x=xp(slots,:)
    endif
    call validate_roster()
    if(step_open.or.stellar_open)call fail('stellar transaction overlaps a particle step')
    if(.not.star.or..not.allocated(tpp).or..not.allocated(mp0).or..not.allocated(indtab)) &
         call fail('stellar transaction requires initialized SSP particle arrays')
    if(.not.native_particles_cached())call fail('stellar transaction begins with a stale source')
    start_x=xp(slots,:);start_v=vp(slots,:)
    next_stellar_identity=0_i8b
    if(np>0)next_stellar_identity=maxval(identities)
    stellar_open=.true.
  end subroutine

  integer(i8b) function native_stellar_identity() result(identity)
    if(.not.stellar_open)call fail('stellar identity requested outside a source transaction')
    if(next_stellar_identity==huge(next_stellar_identity))call fail('stellar identity range exhausted')
    next_stellar_identity=next_stellar_identity+1_i8b
    identity=next_stellar_identity
  end function

  subroutine native_stellar_reconcile(mesh,is_mond)
    type(composite_mesh_t),intent(in) :: mesh
    logical,intent(in) :: is_mond
    integer,allocatable :: current_slots(:),order(:)
    integer(i8b),allocatable :: keys(:)
    logical,allocatable :: retained(:),seen_slots(:)
    integer :: lev,last_level,g,grid,j,p,i,k,count_live,total_live,lo,hi,mid,found,old_count
    real(dp) :: old_mass,new_mass
    if(.not.stellar_open.or.step_open)call fail('invalid stellar roster reconciliation phase')
    if(npart<np)call fail('stellar transaction deleted a live particle')
    allocate(current_slots(npart),keys(npart),order(npart),retained(npart))
    allocate(seen_slots(size(idp)));seen_slots=.false.
    count_live=0;total_live=0;retained=.false.
    ! The SSP transaction uses the owned level lists on MPI ranks.
    ! The serial path reconciles after merging to the base lists.
    last_level=levelmin
    if(qh_mpi)last_level=nlevelmax
    do lev=levelmin,last_level
       do g=1,active(lev)%ngrid
          grid=active(lev)%igrid(g);p=headp(grid)
          do j=1,numbp(grid)
             if(p<1.or.p>size(idp).or.count_live>=npart)call fail('invalid post-source canonical list')
             if(seen_slots(p))call fail('duplicate post-source live slot')
             seen_slots(p)=.true.;total_live=total_live+1
             if(ptypep(p)==PTYPE_SINK)then
                if(.not.qh_sink_sources.or.idp(p)>=0.or.idp(p)<-nsink)call fail('foreign post-source cloud')
             else
                count_live=count_live+1;current_slots(count_live)=p
                keys(count_live)=idp(p);order(count_live)=count_live
             endif
             p=nextp(p)
          enddo
          if(p/=0)call fail('post-source list exceeds declared length')
       enddo
    enddo
    if(total_live/=npart.or.count_live<np.or.any(keys(:count_live)<=0)) &
         call fail('invalid post-source live particle coverage')
    if(count_live>1)call sort_ids(keys,1,count_live,order)
    do j=2,count_live
       if(keys(j)==keys(j-1))call fail('duplicate post-source particle identity')
    enddo
    do i=1,np
       lo=1;hi=count_live;found=0
       do while(lo<=hi)
          mid=(lo+hi)/2
          if(keys(mid)==identities(i))then
             found=mid;exit
          else if(keys(mid)<identities(i))then
             lo=mid+1
          else
             hi=mid-1
          endif
       enddo
       if(found==0)call fail('stellar transaction lost an existing particle identity')
       k=order(found);p=current_slots(k);retained(k)=.true.
       if(ptypep(p)/=species(i))call fail('stellar transaction changed an existing source role')
       if(any(xp(p,:)/=start_x(i,:)).or.any(vp(p,:)/=start_v(i,:))) &
            call fail('isotropic stellar return changed surviving particle position or velocity')
       if(.not.ieee_is_finite(mp(p)).or.mp(p)<0d0.or.mp(p)>masses(i)) &
            call fail('stellar return must leave finite nonnegative nonincreasing stellar mass')
       if(qh_stellar_pic)call check_stellar_age(texp,tpp(p),indtab(p))
       if(species(i)==PTYPE_DM.and.mp(p)/=masses(i))call fail('stellar transaction changed CDM mass')
    enddo
    do j=1,count_live
       if(retained(j))cycle
       p=current_slots(j)
       if(ptypep(p)/=PTYPE_STAR.or.mp(p)<=0d0.or.mp0(p)/=mp(p).or.tpp(p)/=texp.or.indtab(p)/=0d0) &
            call fail('newborn SSP mass, birth time, role or progress is inconsistent')
    enddo
    old_count=np;old_mass=sum(masses);new_mass=sum(mp(current_slots(:count_live)))
    if(qh_mpi)call native_particles_merge_levels()
    ! Keep the originally selected source role, physical cloud width and domain.
    call initialize_roster(mesh,is_mond,canonical=.true.)
    call check_base_lists()
    stellar_open=.false.
    write(*,*) 'RAR_NATIVE_STELLAR_ROSTER_V1',nstep_coarse,t,old_count,np,old_mass,new_mass
  end subroutine

  subroutine native_particles_partition_levels()
    integer :: lev
    if(qh_mpi)call virtual_tree_fine(levelmin)
    do lev=levelmin,nlevelmax
       call kill_tree_fine(lev)
       if(.not.qh_mpi.or.lev==nlevelmax)cycle
       if(numbtot(1,lev+1)>0)call virtual_tree_fine(lev+1)
    enddo
  end subroutine

  subroutine native_particles_merge_levels()
    integer :: lev
    do lev=nlevelmax-1,levelmin,-1
       if(numbtot(1,lev)==0)cycle
       call merge_tree_fine(lev)
       if(qh_mpi)call virtual_tree_fine(lev)
    enddo
  end subroutine

  subroutine check_stellar_age(now,birth,committed)
    real(dp),intent(in)::now,birth,committed
    ! The native SSP progress contract permits deferral of intervals up to 1e-10.
    if(.not.all(ieee_is_finite([now,birth,committed])).or.birth>=now.or.committed<0d0.or. &
         committed>now-birth.or.now-birth-committed>1d-10)call fail('stellar proper age mismatch')
  end subroutine check_stellar_age

  subroutine validate_roster()
    integer :: lev,g,grid
    if(.not.initialized)call fail('roster not initialized')
    if(qh_stellar_pic)then
       if(nDM/=0.or.source_role/='baryon'.or.any(species/=PTYPE_STAR))call fail('nonstellar cosmological PIC source')
    endif
    if(qh_empty_pic)then
       if(np/=0.or.npart/=0.or.nDM/=0.or.source_role/='baryon')call fail('empty PIC roster changed')
       do lev=levelmin,nlevelmax
          do g=1,active(lev)%ngrid
             grid=active(lev)%igrid(g)
             if(numbp(grid)/=0.or.headp(grid)/=0.or.tailp(grid)/=0)call fail('nonempty active PIC list')
          enddo
       enddo
    endif
    if(npart/=live_count)call fail('particle/cloud creation outside source transaction')
    if(any(idp(slots)/=identities).or.any(ptypep(slots)/=species).or.any(mp(slots)/=masses)) &
         call fail('particle identity, source role or mass changed')
    if(.not.all(ieee_is_finite(xp(slots,:))).or..not.all(ieee_is_finite(vp(slots,:))).or. &
         .not.all(ieee_is_finite(masses)).or.any(masses<0d0))call fail('invalid particle state')
  end subroutine

  logical function native_particles_cached() result(ok)
    ok=.false.
    if(.not.initialized)return
    call validate_roster()
    ok=all(xp(slots,:)==source_x)
  end function

  subroutine native_particles_source(mesh,density,is_mond)
    type(composite_mesh_t),intent(in) :: mesh
    real(dp),intent(inout) :: density(:)
    logical,intent(in) :: is_mond
    real(dp),allocatable :: particle_rho(:)
    real(dp) :: max_error,integral,expected
    integer :: p,k,i
    if(.not.initialized)call initialize_roster(mesh,is_mond,canonical=qh_mpi)
    call validate_roster()
    if(mesh%box/=domain_width)call fail('particle assignment domain changed')
    source_x=xp(slots,:)
    if(qh_mpi)then
       call native_cloud_source_mpi(mesh,source_x,cloud_width,masses,density,distributed_clouds)
       return
    endif
    allocate(particle_rho(mesh%n));particle_rho=0d0
    call native_cloud_map(mesh,source_x,cloud_width,ptr,leaf,weights,max_error)
    nweight=size(weights)
    do p=1,np
       do k=ptr(p),ptr(p+1)-1
          i=leaf(k)
          particle_rho(i)=particle_rho(i)+masses(p)*weights(k)/mesh%volume(i)
       enddo
    enddo
    integral=sum(particle_rho*mesh%volume);expected=sum(masses)
    if(abs(integral-expected)>1d-12*max(expected,tiny(1d0)))call fail('particle deposit mass mismatch')
    density=density+particle_rho
    write(*,*) 'RAR_NATIVE_PARTICLE_SOURCE_V1',nstep_coarse,t,np,nweight,expected,integral,max_error
  end subroutine

  subroutine native_particles_force(mesh,force)
    type(composite_mesh_t),intent(in) :: mesh
    real(dp),intent(in) :: force(:,:)
    integer :: p,k
    call validate_roster()
    if(.not.native_particles_cached())call fail('force gather has stale source weights')
    if(qh_mpi)then
       call native_cloud_force_mpi(mesh,distributed_clouds,force,accel)
       return
    endif
    accel=0d0
    do p=1,np
       do k=ptr(p),ptr(p+1)-1
          accel(p,:)=accel(p,:)+weights(k)*force(mesh%cell(leaf(k)),:)
       enddo
    enddo
    if(.not.all(ieee_is_finite(accel)))call fail('nonfinite gathered acceleration')
  end subroutine

  subroutine native_particles_begin(dt)
    real(dp),intent(inout) :: dt
    real(dp) :: speed,acc,bound
    integer :: p,d
    call validate_roster()
    if(step_open.or.stellar_open)call fail('particle step overlaps an unfinished transaction')
    start_x=xp(slots,:);start_v=vp(slots,:);start_a=accel
    do p=1,np
       do d=1,3
          speed=abs(start_v(p,d));acc=abs(start_a(p,d))
          if(speed==0d0.and.acc==0d0)cycle
          ! dt*(|v|+dt*|a|/2)<=distance bounds the prospective drift.
          bound=2d0*displacement_limit/(speed+sqrt(speed**2+2d0*acc*displacement_limit))
          dt=min(dt,bound)
       enddo
    enddo
    step_open=.true.;drifted=.false.
  end subroutine

  subroutine check_base_lists()
    logical,allocatable :: seen(:)
    integer :: g,grid,p,j,i,previous,count_live,count_body,rank,grids
    allocate(seen(size(idp)));seen=.false.;count_live=0;count_body=0
    do rank=1,ncpu
       if(rank==myid)then
          grids=active(levelmin)%ngrid
       else if(qh_mpi)then
          grids=reception(rank,levelmin)%ngrid
       else
          cycle
       endif
       do g=1,grids
          if(rank==myid)then
             grid=active(levelmin)%igrid(g)
          else
             grid=reception(rank,levelmin)%igrid(g)
          endif
          p=headp(grid);previous=0
          do j=1,numbp(grid)
             if(p<1.or.p>size(slot_index))call fail('invalid canonical particle slot')
             i=slot_index(p)
             if(i==0)call fail('canonical list contains a particle outside roster')
             if(i<0)then
                if(.not.qh_sink_sources.or.ptypep(p)/=PTYPE_SINK.or.idp(p)>=0.or.idp(p)<-nsink) &
                     call fail('invalid canonical cloud')
             else
                count_body=count_body+1
             endif
             if(seen(p).or.prevp(p)/=previous)call fail('canonical particle list is duplicated or broken')
             seen(p)=.true.;count_live=count_live+1;previous=p;p=nextp(p)
          enddo
          if(p/=0.or.tailp(grid)/=previous)call fail('canonical list tail/count mismatch')
       enddo
    enddo
    if(count_live/=live_count.or.count_body/=np.or..not.all(seen(slots))) &
         call fail('canonical lists do not cover roster')
  end subroutine

  subroutine native_particles_drift(dt)
    real(dp),intent(in) :: dt
    call validate_roster()
    if(.not.step_open.or.drifted)call fail('invalid particle drift phase')
    if(any(xp(slots,:)/=start_x).or.any(vp(slots,:)/=start_v)) &
         call fail('legacy consumer changed particles within the common step')
    call check_base_lists()
    half_v=start_v+0.5d0*dt*start_a
    if(np>0)then
       if(maxval(abs(dt*half_v))>displacement_limit*(1d0+1d-12))call fail('particle displacement bound')
    endif
    vp(slots,:)=half_v;xp(slots,:)=start_x+dt*half_v
    ! Root merge makes these canonical base lists. Keep coordinates unwrapped
    ! for make_tree's adjacent-grid lookup; it applies periodic wrapping.
    call make_tree_fine(levelmin)
    call check_base_lists()
    if(any(xp(slots,:)<0d0).or.any(xp(slots,:)>=boxlen))call fail('particle periodic relink failed')
    drifted=.true.
  end subroutine

  subroutine native_particle_remap(mesh,after)
    type(composite_mesh_t),intent(in) :: mesh
    logical,intent(in) :: after
    real(dp),allocatable,save :: birth(:,:),velocity(:,:)
    if(step_open.or.stellar_open.or.(allocated(birth).neqv.after))call fail('invalid remap phase')
    call check_base_lists()
    if(.not.native_particles_cached())call fail('remap moved particle centres')
    if(.not.after)then
       allocate(birth(np,5))
       birth(:,1)=tpp(slots);birth(:,2)=mp0(slots);birth(:,3)=indtab(slots)
       if(allocated(tp))birth(:,4)=tp(slots)
       if(allocated(zp))birth(:,5)=zp(slots)
       velocity=vp(slots,:)
    else
       if(any(tpp(slots)/=birth(:,1)).or.any(mp0(slots)/=birth(:,2)).or.any(indtab(slots)/=birth(:,3)).or. &
            any(vp(slots,:)/=velocity))call fail('remap changed stellar history or velocity')
       if(allocated(tp))then
          if(any(tp(slots)/=birth(:,4)))call fail('remap changed stellar formation time')
       endif
       if(allocated(zp))then
          if(any(zp(slots)/=birth(:,5)))call fail('remap changed stellar abundance')
       endif
       deallocate(birth,velocity)
       ! Base-grid lists may belong to a reception rank after the drift.
       ! The SSP endpoint obtains each live particle's level on its owner.
       if(.not.qh_mpi)then
          if(cloud_width<minval(mesh%width))call fail('remapped mesh cannot resolve stellar cloud')
          displacement_limit=0.5d0*minval(mesh%width)
          call refresh_particle_levels()
       endif
    endif
  end subroutine

  subroutine refresh_particle_levels()
    integer :: p,grid,lev,child,d
    real(dp) :: q(3)
    do p=1,np
       q=xp(slots(p),:)/boxlen;grid=son(1)
       do lev=1,nlevelmax
          child=1
          do d=1,3
             if(q(d)>=xg(grid,d))child=child+2**(d-1)
          enddo
          if(son(ICELL_OF(grid,child))==0)exit
          grid=son(ICELL_OF(grid,child))
       enddo
       if(lev>nlevelmax)call fail('particle centre has no containing leaf')
       levelp(slots(p))=lev
    enddo
  end subroutine

  subroutine native_particles_finish(dt)
    real(dp),intent(in) :: dt
    integer :: p,grid,lev,child,d,unit,ios,status
    real(dp) :: q(3)
    character(len=8) :: env
    character(len=80) :: filename
    if(.not.step_open.or..not.drifted)call fail('invalid endpoint particle kick')
    call validate_roster()
    vp(slots,:)=half_v+0.5d0*dt*accel
    if(.not.qh_mpi)call refresh_particle_levels()
    call validate_roster()
    env='';call get_environment_variable('RAR_QUMOND_GRAVITY_KICKS',env,status=status)
    if(status==0.and.trim(env)=='1')then
       if(qh_mpi)then
          write(filename,'("particle_step_",I5.5,"_rank",I5.5,".tsv")')nstep_coarse,myid
       else
          write(filename,'("particle_step_",I5.5,".tsv")')nstep_coarse
       endif
       open(newunit=unit,file=trim(filename),status='new',action='write',iostat=ios)
       if(ios/=0)call fail('particle transaction export already exists or cannot be created')
       write(unit,'(A)') '# slot id species mass dt x0[3] v0[3] a0[3] vhalf[3] x1[3] a1[3] v1[3]'
       do p=1,np
          write(unit,'(3(I0,1X),23(ES24.16,1X))')slots(p),identities(p),species(p),masses(p),dt, &
               start_x(p,:),start_v(p,:),start_a(p,:),half_v(p,:),xp(slots(p),:),accel(p,:),vp(slots(p),:)
       enddo
       close(unit)
    endif
    write(*,*) 'RAR_NATIVE_PARTICLE_END_V1',nstep_coarse,t,np,sum(masses)
    step_open=.false.;drifted=.false.
  end subroutine

  subroutine native_particles_export(epoch)
    integer,intent(in) :: epoch
    integer :: unit,ios,p
    character(len=80) :: filename
    if(qh_mpi)then
       write(filename,'("particles_epoch_",I5.5,"_rank",I5.5,".tsv")')epoch,myid
    else
       write(filename,'("particles_epoch_",I5.5,".tsv")')epoch
    endif
    open(newunit=unit,file=trim(filename),status='new',action='write',iostat=ios)
    if(ios/=0)call fail('particle source export already exists or cannot be created')
    write(unit,'(A,1X,ES24.16,1X,A)') '# cloud_width',cloud_width,trim(source_role)
    write(unit,'(A,1X,I0,1X,ES24.16)') '# epoch',nstep_coarse,t
    write(unit,'(A)') '# slot id species mass x[3] v[3] acceleration[3]; endpoint source velocities precede final kick'
    do p=1,np
       write(unit,'(3(I0,1X),10(ES24.16,1X))')slots(p),identities(p),species(p),masses(p), &
            xp(slots(p),:),vp(slots(p),:),accel(p,:)
    enddo
    close(unit)
  end subroutine
end module qumond_composite_particles
