# Fable follow-up review of the MPI sink-tree proposal

Q-GOAL. Evaluate a safe, scalable tree rebuild for the user's LCDM–QUMOND galaxy comparison. The hydro target uses cooling, metal enrichment, stellar and AGN feedback. Dust and ray tracing are excluded. Q-LEAN. Identify the smallest decisive tests without replacing the science run with an open-ended test programme.

Your first read-only review proposed the sequence make_tree_fine, kill_tree_fine, virtual_tree_fine, kill_tree_fine below levelmin. You explicitly said you had not seen the body of kill_tree_fine. Inspection now shows that each call resets all next-level headp, tailp, and numbp lists before moving particles. A second unmodified call can therefore orphan the children built by the first. Do not recommend that sequence with the existing routine.

Please review this candidate alternative. Retain kill_tree_fine's exact current entry point and behavior for all existing callers. Factor its body into an explicit internal implementation accepting a mandatory logical reset_children argument, with an ordinary wrapper passing true. Add a separate named append wrapper passing false. For standard gravity only and strictly below levelmin, use make_tree_fine, kill_tree_fine (reset and descend), virtual_tree_fine, then the append wrapper (descend remaining received parents without resetting existing children). Leave the QUMOND sink-source path and every level at or above levelmin exactly as before. No production code has been changed.

Examine list aliasing between active/reception grids, fast-relink semantics, MPI transfer order, parent/child linked lists, periodic boundary crossing, sink canonical/cloud counts, source creation, restart, and any implicit Fortran interface or OpenMP dangers. State whether you can actually establish correctness from the attached excerpts and identify counterexamples or missing information. Recommend limited implementation only if warranted. Require exact ID uniqueness and mass, momentum, ownership and level checks, as well as seeded, fresh-seed, merger, boundary and restart cases. Do not equate a serial check with MPI correctness.

Existing review and actual source excerpts follow. Each source excerpt comes from the build-base source revision dc1f2173e99278085301d8cc63d55900778cd057. This request is read-only.

## Prior review

```
# Fable review: sink tree rebuild order (G434, job 1766766)

**Verdict:** the diagnosis is established, but the evidence is not yet sufficient to recommend the candidate exactly as written. A three-call variant (`make`, `kill`, `virtual`, `kill` below `levelmin`) is the limited patch I would recommend instead.

**Basis:** I reviewed only the four excerpts in your message. This session has no file tools, so I could not open the plan document or the bodies of `make_tree_fine`, `kill_tree_fine`, `virtual_tree_fine`, `kjhan_create_cloud` or `grow_particle_bundle`. Claims about those rest on stock RAMSES semantics and are marked as such.

## Q-GOAL

The change advances the goal, with one correctness gap and one scope gap.

**Diagnosis (confirmed by the numbers).**
- `merge_tree_fine` gathers every rank's particles into its local copy of the level-1 grid, including reception grids (`sink_particle` 70–74; `particle_tree` 834–839, 850).
- On seven of eight ranks that level-1 grid is a reception grid. The rebuild then calls `virtual_tree_fine(1)` before `kill_tree_fine(1)` (`sink_particle` 105–111), so each non-owner ships its whole particle set to the level-1 owner.
- 75,559,226 − 66,264,062 = 9,295,164, which is about one rank's share (1/8 would be 9,444,903). The receiver was short by 43,559,226 slots.
- This needs no sinks at all. It is an O(N_total) single-rank funnel on every coarse step, so it is a scalability blocker in its own right.

**Correctness gap in the candidate.**
- With `make`, `kill`, `virtual`, a particle received at level L < `levelmin` arrives after `kill_tree_fine(L)` has run. Nothing later descends it: the final loop only merges down to `levelmin` (`sink_particle` 144–147).
- Such a particle would sit below `levelmin`, unmoved and undeposited, until the next `create_sink`. That is a silent mass and momentum defect.
- The `init_tree` precedent (`particle_tree` 158–162) does not transfer. There, every particle is in its own domain. Here, clouds have just been recreated and sinks moved or merged (`sink_particle` 87–98).
- The candidate is safe only if every particle on a rank lies inside a locally present `levelmin` grid at rebuild time. That roughly means cloud radius plus merger displacement stays within the `levelmin` ghost layer; I have not seen the cloud radius parameter.
- The comment at `sink_particle` 107–108 records that the kill-then-receive order already stranded clouds "on coarse MPI levels". The plan must say at which levels and whether the cause was QUMOND-specific. If it was below `levelmin` and generic, the candidate reintroduces it.

**Recommended limited patch.** Below `levelmin`, use `make_tree_fine`, `kill_tree_fine`, `virtual_tree_fine`, `kill_tree_fine`.
- The first kill descends the bulk locally, so only the residual is sent and the funnel disappears.
- The second kill descends what was received, as the current order does.
- By my reasoning the end state is never worse than the current order: a particle left at L is in a cell where the level-L owner has no local child, and the current order strands it there too.
- The second pass sees only the residual, so its cost is negligible.

**Scope gap.** The QUMOND path keeps the funnel. That is tolerable while the QUMOND arm is baryon-only with few particles, but the two arms then run different tree code and QUMOND will hit the same wall at scale. If the variant passes on LCDM, apply it to all paths below `levelmin` as a follow-up and drop the gravity-model branch.

**Points examined.**

| Topic | Finding |
|---|---|
| MPI collectives | Safe if the branch predicate uses only rank-uniform scalars (`ilevel`, `levelmin`, `qh_*`), so every rank makes the same calls per level. Use the same predicate as lines 46 and 48. |
| Local/global mismatch | `numbp_free_tot` is reduced at `particle_tree` 1098, but the decision at 1100–1104 is rank-local. `grow_particle_bundle` must contain no collective. This is separate from the patch but worth checking. |
| Empty or newly seeded sinks | No extra exposure. The `nsink==0` case exercises the pure tree path and is the cleanest test. |
| Multiple sinks, merger, boundary crossing | These matter only through the invariant above. A sink near a domain boundary is the risk case. |
| Canonical map and Bondi | Unaffected. The refresh at `sink_particle` 117 follows the rebuild in either order. |
| Mass and momentum | The rebuild does no arithmetic. The only failure modes are loss, duplication or stranding. |
| Restart | The stored state should be unchanged and restart already uses the kill-then-virtual order in `init_tree`. Local slot order will differ, so compare by particle id. |
| Child grids | Not verified. Whether a level-L owner always holds the child grid for each of its cells depends on the reception-grid construction, which I could not read. |

## Q-LEAN

Three runs, all using the existing census hooks at `sink_particle` 101 and 113:

1. **Failing case rerun.** Run G434 on 8 ranks through the first `create_sink`. Pass criteria:
   - level-1 migration is near zero and peak slot use stays near the pre-rebuild value;
   - global particle count, Σm and Σmv are identical before and after the rebuild;
   - the all-rank count of particles resident below `levelmin` after the rebuild is zero (keep this as a permanent fatal check);
   - no particles remain in reception grids at or above `levelmin`.
2. **Old versus new on a reduced case.** Use 8 ranks at a particle count where the old order fits. Include two existing sinks with one beside a domain boundary, and an open seed window so one sink is created. After one coarse step, the id-sorted particle table (x, v, m, level, rank) and the sink table must match exactly.
3. **Restart.** Continue run 2 from its output for one more step and compare with the uninterrupted run.

The single-rank run in progress is a serial regression only, since it does not exercise the MPI exchange.

```

## particle_tree kill_tree_fine and child routines

```
 463 subroutine kill_tree_fine(ilevel)
 464   use pm_commons
 465   use amr_commons
 466   implicit none
 467   integer::ilevel
 468   !------------------------------------------------------------------------
 469   ! This routine sorts particle between ilevel grids and their
 470   ! ilevel+1 children grids. Particles are disconnected from their parent
 471   ! grid linked list and connected to their corresponding child grid linked
 472   ! list. If the  child grid does not exist, the particle is left to its
 473   ! original parent grid.
 474   !------------------------------------------------------------------------
 475   integer::igrid,jgrid,ipart,jpart,next_part
 476   integer::i,ig,ip,npart1,icpu
 477 #ifndef _OPENMP
 478   integer,dimension(1:nvector),save::ind_grid,ind_part,ind_grid_part
 479 #else
 480   integer,target,allocatable::P_ig_kt(:,:),P_ip_kt(:,:),P_igp_kt(:,:)
 481   integer,pointer::ind_grid(:),ind_part(:),ind_grid_part(:)
 482   common /omp_ktf_ptrs/ ind_grid, ind_part, ind_grid_part
 483   !$omp threadprivate(/omp_ktf_ptrs/)
 484   integer::mythread,nthreads
 485   common /omp_ktf_thr/ mythread, nthreads
 486   !$omp threadprivate(/omp_ktf_thr/)
 487   integer::ncache,nx_loc
 488   real(dp)::dx,scale
 489   real(dp),dimension(1:3)::skip_loc
 490 #endif
 491 
 492   if(numbtot(1,ilevel)==0)return
 493   if(ilevel==nlevelmax)return
 494   if(numbtot(1,ilevel+1)==0)return
 495   if(verbose)write(*,111)ilevel
 496 
 497   ! Reset all linked lists at level ilevel+1
 498 !$omp parallel do private(i)
 499   do i=1,active(ilevel+1)%ngrid
 500      headp(active(ilevel+1)%igrid(i))=0
 501      tailp(active(ilevel+1)%igrid(i))=0
 502      numbp(active(ilevel+1)%igrid(i))=0
 503   end do
 504   do icpu=1,ncpu
 505 !$omp parallel do private(i)
 506      do i=1,reception(icpu,ilevel+1)%ngrid
 507         headp(reception(icpu,ilevel+1)%igrid(i))=0
 508         tailp(reception(icpu,ilevel+1)%igrid(i))=0
 509         numbp(reception(icpu,ilevel+1)%igrid(i))=0
 510      end do
 511   end do
 512 
 513 #ifdef _OPENMP
 514   !$omp parallel
 515   mythread=omp_get_thread_num()
 516   nthreads=omp_get_num_threads()
 517   !$omp end parallel
 518   allocate(P_ig_kt(1:nvector,0:nthreads-1))
 519   allocate(P_ip_kt(1:nvector,0:nthreads-1))
 520   allocate(P_igp_kt(1:nvector,0:nthreads-1))
 521   !$omp parallel
 522   ind_grid => P_ig_kt(:,mythread)
 523   ind_part => P_ip_kt(:,mythread)
 524   ind_grid_part => P_igp_kt(:,mythread)
 525   !$omp end parallel
 526 
 527   dx=0.5D0**ilevel
 528   nx_loc=icoarse_max-icoarse_min+1
 529   scale=boxlen/dble(nx_loc)
 530   skip_loc=(/0.0d0,0.0d0,0.0d0/)
 531   if(ndim>0)skip_loc(1)=dble(icoarse_min)
 532   if(ndim>1)skip_loc(2)=dble(jcoarse_min)
 533   if(ndim>2)skip_loc(3)=dble(kcoarse_min)
 534 #endif
 535 
 536   ! Sort particles between ilevel and ilevel+1
 537 
 538   ! Loop over cpus
 539   do icpu=1,ncpu
 540 #ifdef _OPENMP
 541      if(icpu==myid)then
 542         ncache=active(ilevel)%ngrid
 543      else
 544         ncache=reception(icpu,ilevel)%ngrid
 545      end if
 546      ! Grid-level parallel: each parent's children are unique, no conflicts
 547 !$omp parallel do private(igrid,npart1,ipart,jpart,next_part,ig,ip) &
 548 !$omp& schedule(dynamic,128)
 549      do jgrid=1,ncache
 550         if(icpu==myid)then
 551            igrid=active(ilevel)%igrid(jgrid)
 552         else
 553            igrid=reception(icpu,ilevel)%igrid(jgrid)
 554         end if
 555         npart1=numbp(igrid)
 556         if(npart1>0)then
 557            if(particle_tree_fast_relink.and. &
 558                 ilevel<=particle_tree_fast_relink_maxlevel)then
 559               call kill_tree_grid_relink(igrid,dx,scale,skip_loc)
 560            else
 561               ig=1
 562               ind_grid(1)=igrid
 563               ip=0
 564               ipart=headp(igrid)
 565               do jpart=1,npart1
 566                  next_part=nextp(ipart)
 567                  ip=ip+1
 568                  ind_part(ip)=ipart
 569                  ind_grid_part(ip)=1
 570                  if(ip==nvector)then
 571                     call kill_tree(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
 572                     ip=0
 573                  end if
 574                  ipart=next_part
 575               end do
 576               if(ip>0)call kill_tree(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
 577            end if
 578         end if
 579      end do
 580 #else
 581      igrid=headl(icpu,ilevel)
 582      ig=0
 583      ip=0
 584      ! Loop over grids
 585      do jgrid=1,numbl(icpu,ilevel)
 586         npart1=numbp(igrid)  ! Number of particles in the grid
 587         if(npart1>0)then
 588            ig=ig+1
 589            ind_grid(ig)=igrid
 590            ipart=headp(igrid)
 591            ! Loop over particles
 592            do jpart=1,npart1
 593               ! Save next particle   <--- Very important !!!
 594               next_part=nextp(ipart)
 595               if(ig==0)then
 596                  ig=1
 597                  ind_grid(ig)=igrid
 598               end if
 599               ip=ip+1
 600               ind_part(ip)=ipart
 601               ind_grid_part(ip)=ig
 602               if(ip==nvector)then
 603                  call kill_tree(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
 604                  ip=0
 605                  ig=0
 606               end if
 607               ipart=next_part  ! Go to next particle
 608            end do
 609            ! End loop over particles
 610         end if
 611         igrid=next(igrid)   ! Go to next grid
 612      end do
 613      ! End loop over grids
 614      if(ip>0)call kill_tree(ind_grid,ind_part,ind_grid_part,ig,ip,ilevel)
 615 #endif
 616   end do
 617   ! End loop over cpus
 618 
 619 #ifdef _OPENMP
 620   deallocate(P_ig_kt,P_ip_kt,P_igp_kt)
 621 #endif
 622 
 623 111 format('   Entering kill_tree_fine for level ',I2)
 624 
 625 end subroutine kill_tree_fine
 626 !################################################################
 627 !################################################################
 628 !################################################################
 629 !################################################################
 630 subroutine kill_tree_grid_relink(igrid,dx,scale,skip_loc)
 631   use amr_commons
 632   use pm_commons
 633 #include "amr_index.h"
 634   implicit none
 635   integer,intent(in)::igrid
 636   real(dp),intent(in)::dx,scale
 637   real(dp),dimension(1:3),intent(in)::skip_loc
 638   !------------------------------------------------------------------------
 639   ! Rebuild one parent in a single linked-list pass while retaining add_list
 640   ! semantics for reception/active aliases.  The generic kill_tree path first
 641   ! removes every moving particle from its parent and then appends it to a
 642   ! child.  Here the parent list is cleared once and every particle is added
 643   ! exactly once to either its refined child or back to the parent.
 644   !------------------------------------------------------------------------
 645   integer::ipart,npart1,jpart,np,i,idim,ind,igrid_son
 646   integer,dimension(1:nvector)::ind_part,dest_grid
 647   logical,dimension(1:nvector)::move_particle
 648   logical::inside
 649   real(dp)::xcoord
 650 
 651   npart1=numbp(igrid)
 652   if(npart1<=0)return
 653 
 654   ipart=headp(igrid)
 655   headp(igrid)=0
 656   tailp(igrid)=0
 657   numbp(igrid)=0
 658   jpart=0
 659 
 660   do while(jpart<npart1)
 661      np=min(nvector,npart1-jpart)
 662      do i=1,np
 663         ind_part(i)=ipart
 664         ipart=nextp(ipart)
 665      end do
 666 
 667      !$omp simd private(ind,idim,xcoord,inside,igrid_son)
 668      do i=1,np
 669         ind=1
 670         inside=.true.
 671         do idim=1,ndim
 672            xcoord=xp(ind_part(i),idim)/scale+skip_loc(idim)
 673            inside=inside.and.xcoord>=xg(igrid,idim)-dx.and. &
 674                 xcoord<xg(igrid,idim)+dx
 675            if(xcoord>=xg(igrid,idim))ind=ind+2**(idim-1)
 676         end do
 677         dest_grid(i)=igrid
 678         if(inside)then
 679            igrid_son=son(ICELL_OF(igrid,ind))
 680            if(igrid_son>0)dest_grid(i)=igrid_son
 681         end if
 682      end do
 683 
 684      move_particle(1:np)=.true.
 685      call add_list(ind_part,dest_grid,move_particle,np)
 686      jpart=jpart+np
 687   end do
 688 
 689 end subroutine kill_tree_grid_relink
 690 !################################################################
 691 !################################################################
 692 !################################################################
 693 !################################################################
 694 subroutine kill_tree(ind_grid,ind_part,ind_grid_part,ng,np,ilevel)
 695   use amr_commons
 696   use pm_commons
 697 #include "amr_index.h"
 698   implicit none
 699   integer::ng,np,ilevel
 700   integer,dimension(1:nvector)::ind_grid
 701   integer,dimension(1:nvector)::ind_grid_part,ind_part
 702   !-----------------------------------------------------------------------
 703   ! This routine is called by subroutine kill_tree_fine.
 704   !-----------------------------------------------------------------------
 705   integer::i,j,idim,nx_loc
 706   real(dp)::dx,xxx,scale
 707   ! Grid based arrays
 708 #ifndef _OPENMP
 709   real(dp),dimension(1:nvector,1:ndim),save::x0
 710   ! Particle based arrays
 711   integer,dimension(1:nvector),save::igrid_son,ind_son
 712   integer,dimension(1:nvector),save::list1,list2
 713   logical,dimension(1:nvector),save::ok
 714 #else
 715   real(dp),dimension(1:nvector,1:ndim)::x0
 716   integer,dimension(1:nvector)::igrid_son,ind_son
 717   integer,dimension(1:nvector)::list1,list2
 718   logical,dimension(1:nvector)::ok
 719 #endif
 720   real(dp),dimension(1:3)::skip_loc
 721 
 722   ! Mesh spacing in that level
 723   dx=0.5D0**ilevel
 724   nx_loc=(icoarse_max-icoarse_min+1)
 725   skip_loc=(/0.0d0,0.0d0,0.0d0/)
 726   if(ndim>0)skip_loc(1)=dble(icoarse_min)
 727   if(ndim>1)skip_loc(2)=dble(jcoarse_min)
 728   if(ndim>2)skip_loc(3)=dble(kcoarse_min)
 729   scale=boxlen/dble(nx_loc)
 730 
 731   ! Compute lower left corner of grid
 732   do idim=1,ndim
 733      do i=1,ng
 734         x0(i,idim)=xg(ind_grid(i),idim)-dx
 735      end do
 736   end do
 737 
 738   ! Select only particles within grid boundaries
 739   ok(1:np)=.true.
 740   do idim=1,ndim
 741      do j=1,np
 742         xxx=(xp(ind_part(j),idim)/scale+skip_loc(idim)-x0(ind_grid_part(j),idim))/dx
 743         ok(j)=ok(j) .and. (xxx >= 0.d0 .and. xxx < 2.0d0)
 744      end do
 745   end do
 746 
 747   ! Determines in which son particles sit
 748   ind_son(1:np)=0
 749   do idim=1,ndim
 750      do j=1,np
 751         i=int((xp(ind_part(j),idim)/scale+skip_loc(idim)-x0(ind_grid_part(j),idim))/dx)
 752         ind_son(j)=ind_son(j)+i*2**(idim-1)
 753      end do
 754   end do
 755   do j=1,np
 756      ind_son(j)=ICELL_OF(ind_grid(ind_grid_part(j)),ind_son(j)+1)
 757   end do
 758 
 759   ! Determine which son cell is refined
 760   igrid_son(1:np)=0
 761   do j=1,np
 762      if(ok(j))igrid_son(j)=son(ind_son(j))
 763   end do
 764   do j=1,np
 765      ok(j)=igrid_son(j)>0
 766   end do
 767 
 768   ! Compute particle linked list
 769   do j=1,np
 770      if(ok(j))then
 771         list1(j)=ind_grid(ind_grid_part(j))
 772         list2(j)=igrid_son(j)
 773      end if
 774   end do
 775 
 776   ! Remove particles from their original linked lists
 777   call remove_list(ind_part,list1,ok,np)
 778   ! Add particles to their new linked lists
 779   call add_list(ind_part,list2,ok,np)
 780 
 781 end subroutine kill_tree
 782 !################################################################
 783 !################################################################
 784 !################################################################
 785 !################################################################
```

## particle_tree virtual_tree_fine

```
 897 subroutine virtual_tree_fine(ilevel)
 898   use pm_commons
 899   use amr_commons
 900   use ksection
 901   use mpi_large, only: mpi_large_isend_dp,mpi_large_irecv_dp
 902   implicit none
 903 #ifndef WITHOUTMPI
 904   include 'mpif.h'
 905 #endif
 906   integer::ilevel
 907   !-----------------------------------------------------------------------
 908   ! This subroutine move particles across processors boundaries.
 909   !-----------------------------------------------------------------------
 910   integer::igrid,ipart,jpart,ncache_tot,next_part
 911   integer::ip,ipcom,npart1,icpu,ncache
 912   integer::info,buf_count,tag=101,tagf=102,tagu=102
 913   integer::countsend,countrecv
 914 #ifndef WITHOUTMPI
 915   integer,dimension(MPI_STATUS_SIZE,2*ncpu)::statuses
 916   integer,dimension(2*ncpu)::reqsend,reqrecv
 917   integer,dimension(ncpu)::sendbuf,recvbuf
 918   integer::ntotal_ksec,nrecv_ksec,idx_ksec
 919   real(dp),allocatable::sbuf_ksec(:,:),rbuf_ksec(:,:)
 920   integer,allocatable::dcpu_ksec(:)
 921 #endif
 922   integer,dimension(1:nvector),save::ind_part,ind_list,ind_com
 923   logical::ok_free,ok_all
 924   integer::particle_data_width
 925 
 926   if(numbtot(1,ilevel)==0)return
 927   if(verbose)write(*,111)ilevel
 928 
 929 #ifdef WITHOUTMPI
 930   return
 931 #endif
 932 
 933 #ifndef WITHOUTMPI
 934   ! Count particle sitting in virtual boundaries
 935   do icpu=1,ncpu
 936      reception(icpu,ilevel)%npart=0
 937      do igrid=1,reception(icpu,ilevel)%ngrid
 938         reception(icpu,ilevel)%npart=reception(icpu,ilevel)%npart+&
 939              & numbp(reception(icpu,ilevel)%igrid(igrid))
 940      end do
 941      sendbuf(icpu)=reception(icpu,ilevel)%npart
 942   end do
 943 
 944   ! Calculate how many particle properties are being transferred
 945   ! Base: twondim (xp,vp) + 1 (mp) + 1 (ptypep)
 946   particle_data_width = twondim+2
 947   if(star.or.sink) then
 948      if(metal) then
 949         particle_data_width=particle_data_width+5+nelt
 950      else
 951         particle_data_width=particle_data_width+4+nelt
 952      endif
 953   endif
 954 
 955 #ifdef OUTPUT_PARTICLE_POTENTIAL
 956   particle_data_width=particle_data_width+1
 957 #endif
 958 
 959   ! Atomic Dark Matter: add edp + xh2p fields
 960   if(use_adm) particle_data_width = particle_data_width + 2
 961 
 962   ! Allocate communication buffer in emission
 963   do icpu=1,ncpu
 964      ncache=reception(icpu,ilevel)%npart
 965      if(ncache>0)then
 966         ! Allocate reception buffer
 967         allocate(reception(icpu,ilevel)%fp(1:ncache,1:3))
 968         allocate(reception(icpu,ilevel)%up(1:ncache,1:particle_data_width))
 969      end if
 970   end do
 971 
 972   ! Gather particle in communication buffer
 973   do icpu=1,ncpu
 974      if(reception(icpu,ilevel)%npart>0)then
 975      ! Gather particles by vector sweeps
 976      ipcom=0
 977      ip=0
 978      do igrid=1,reception(icpu,ilevel)%ngrid
 979         npart1=numbp(reception(icpu,ilevel)%igrid(igrid))
 980         ipart =headp(reception(icpu,ilevel)%igrid(igrid))
 981         ! Loop over particles
 982         do jpart=1,npart1
 983            ! Save next particle  <--- Very important !!!
 984            next_part=nextp(ipart)
 985            ip=ip+1
 986            ipcom=ipcom+1
 987            ind_com (ip)=ipcom
 988            ind_part(ip)=ipart
 989            ind_list(ip)=reception(icpu,ilevel)%igrid(igrid)
 990            reception(icpu,ilevel)%fp(ipcom,1)=igrid
 991            if(ip==nvector)then
 992               call fill_comm(ind_part,ind_com,ind_list,ip,ilevel,icpu)
 993               ip=0
 994            end if
 995            ipart=next_part  ! Go to next particle
 996         end do
 997      end do
 998      if(ip>0)call fill_comm(ind_part,ind_com,ind_list,ip,ilevel,icpu)
 999      end if
1000   end do
1001 
1002   ! Communicate virtual particle number to parent cpu
1003   if(ordering=='ksection') then
1004      ntotal_ksec = 0
1005      do icpu = 1, ncpu
1006         if(sendbuf(icpu) > 0) ntotal_ksec = ntotal_ksec + 1
1007      end do
1008      allocate(sbuf_ksec(1:2, 1:max(ntotal_ksec,1)))
1009      allocate(dcpu_ksec(1:max(ntotal_ksec,1)))
1010      idx_ksec = 0
1011      do icpu = 1, ncpu
1012         if(sendbuf(icpu) > 0) then
1013            idx_ksec = idx_ksec + 1
1014            dcpu_ksec(idx_ksec) = icpu
1015            sbuf_ksec(1, idx_ksec) = dble(myid)
1016            sbuf_ksec(2, idx_ksec) = dble(sendbuf(icpu))
1017         end if
1018      end do
1019      call ksection_exchange_dp(sbuf_ksec, ntotal_ksec, dcpu_ksec, 2, rbuf_ksec, nrecv_ksec)
1020      recvbuf = 0
1021      do idx_ksec = 1, nrecv_ksec
1022         recvbuf(nint(rbuf_ksec(1, idx_ksec))) = nint(rbuf_ksec(2, idx_ksec))
1023      end do
1024      deallocate(sbuf_ksec, dcpu_ksec, rbuf_ksec)
1025   else
1026      call MPI_ALLTOALL(sendbuf,1,MPI_INTEGER,recvbuf,1,MPI_INTEGER,MPI_COMM_WORLD,info)
1027   end if
1028 
1029   ! Allocate communication buffer in reception
1030   do icpu=1,ncpu
1031      emission(icpu,ilevel)%npart=recvbuf(icpu)
1032      ncache=emission(icpu,ilevel)%npart
1033      if(ncache>0)then
1034         ! Allocate reception buffer
1035         allocate(emission(icpu,ilevel)%fp(1:ncache,1:3))
1036         allocate(emission(icpu,ilevel)%up(1:ncache,1:particle_data_width))
1037      end if
1038   end do
1039 
1040   ! Receive particles
1041   countrecv=0
1042   do icpu=1,ncpu
1043      ncache=emission(icpu,ilevel)%npart
1044      if(ncache>0)then
1045         buf_count=ncache*3
1046         countrecv=countrecv+1
1047 #ifndef LONGINT
1048         call MPI_IRECV(emission(icpu,ilevel)%fp,buf_count, &
1049              & MPI_INTEGER,icpu-1,&
1050              & tagf,MPI_COMM_WORLD,reqrecv(countrecv),info)
1051 #else
1052         call MPI_IRECV(emission(icpu,ilevel)%fp,buf_count, &
1053              & MPI_INTEGER8,icpu-1,&
1054              & tagf,MPI_COMM_WORLD,reqrecv(countrecv),info)
1055 #endif
1056         countrecv=countrecv+1
1057         call mpi_large_irecv_dp(emission(icpu,ilevel)%up,ncache, &
1058              particle_data_width,icpu-1,tagu,MPI_COMM_WORLD, &
1059              reqrecv(countrecv),info)
1060      end if
1061   end do
1062 
1063   ! Send particles
1064   countsend=0
1065   do icpu=1,ncpu
1066      ncache=reception(icpu,ilevel)%npart
1067      if(ncache>0)then
1068         buf_count=ncache*3
1069         countsend=countsend+1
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
1136      end if
1137      ncache=reception(icpu,ilevel)%npart
1138      if(ncache>0)then
1139         deallocate(reception(icpu,ilevel)%fp)
1140         deallocate(reception(icpu,ilevel)%up)
1141      end if
1142   end do
1143 #endif
1144 
1145 111 format('   Entering virtual_tree_fine for level ',I2)
1146 end subroutine virtual_tree_fine
1147 !################################################################
1148 !################################################################
1149 !################################################################
1150 !################################################################
1151 subroutine fill_comm(ind_part,ind_com,ind_list,np,ilevel,icpu)
1152   use pm_commons
1153   use amr_commons
```

## particle list append and removal

```
   1 !################################################################
   2 !################################################################
   3 !################################################################
   4 !################################################################
   5 subroutine add_list(ind_part,ind_grid,ok,np)
   6   use amr_commons
   7   use pm_commons
   8   implicit none
   9   integer, intent(in)::np
  10   integer,dimension(1:nvector), intent(in)::ind_part,ind_grid
  11   logical,dimension(1:nvector), intent(in)::ok
  12   !
  13   ! Add particles to their new linked lists
  14   !
  15   integer::j
  16 
  17   do j=1,np
  18      if(ok(j))then
  19         if (numbp(ind_grid(j)) > 0) then
  20            ! Add particle at the tail of its linked list
  21            nextp(tailp(ind_grid(j))) = ind_part(j)
  22            prevp(ind_part(j)) = tailp(ind_grid(j))
  23            nextp(ind_part(j))=0
  24            tailp(ind_grid(j)) = ind_part(j)
  25            numbp(ind_grid(j)) = numbp(ind_grid(j)) + 1
  26         else
  27            ! Initialise linked list
  28            headp(ind_grid(j)) = ind_part(j)
  29            tailp(ind_grid(j)) = ind_part(j)
  30            prevp(ind_part(j))=0
  31            nextp(ind_part(j))=0
  32            numbp(ind_grid(j)) = 1
  33         end if
  34      end if
  35   end do
  36 
  37 end subroutine add_list
  38 !################################################################
  39 !################################################################
  40 !################################################################
   1 !################################################################
   2 !################################################################
   3 !################################################################
   4 !################################################################
   5 subroutine remove_list(ind_part,ind_grid,ok,np)
   6   use amr_commons
   7   use pm_commons
   8   implicit none
   9   integer, intent(in)::np
  10   integer,dimension(1:nvector), intent(in)::ind_part,ind_grid
  11   logical,dimension(1:nvector), intent(in)::ok
  12   !----------------------------------------------------
  13   ! Remove particles from their original linked lists
  14   !----------------------------------------------------
  15   integer::j
  16   do j=1,np
  17      if(ok(j))then
  18         if(prevp(ind_part(j)) .ne. 0) then
  19            if( nextp(ind_part(j)) .ne. 0 )then
  20               nextp(prevp(ind_part(j)))=nextp(ind_part(j))
  21               prevp(nextp(ind_part(j)))=prevp(ind_part(j))
  22            else
  23               nextp(prevp(ind_part(j)))=0
  24               tailp(ind_grid(j))=prevp(ind_part(j))
  25            end if
  26         else
  27            if(nextp(ind_part(j)) .ne. 0)then
  28               prevp(nextp(ind_part(j)))=0
  29               headp(ind_grid(j))=nextp(ind_part(j))
  30            else
  31               headp(ind_grid(j))=0
  32               tailp(ind_grid(j))=0
  33            end if
  34         end if
  35         numbp(ind_grid(j))=numbp(ind_grid(j))-1
  36      end if
  37   end do
  38 end subroutine remove_list
  39 !################################################################
  40 !################################################################
  41 !################################################################
  42 !################################################################
  43 subroutine remove_free(ind_part,np)
  44   use amr_commons
  45   use pm_commons
  46   implicit none
  47   integer, intent(in) :: np
  48   integer, dimension(1:nvector), intent(out)::ind_part
  49   !-----------------------------------------------
  50   ! Get np particle from free memory linked list
  51   !-----------------------------------------------
  52   integer::j,ipart
  53   do j=1,np
  54      ipart=headp_free
  55      ind_part(j)=ipart
  56      numbp_free=numbp_free-1
  57      if(numbp_free<0)then
  58         write(*,*)'No more free memory'
  59         write(*,*)'in PE ',myid
  60         write(*,*)'Increase npartmax'
  61         call clean_stop
  62      end if
  63      headp_free=nextp(headp_free)
  64   end do
  65   npart=npartmax-numbp_free
  66 end subroutine remove_free
```

## sink tree rebuild

```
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
