# Code implementation and structure review: G434 sink MPI tree

Q-GOAL first: assess whether this narrow experimental change serves the Lambda-CDM versus QUMOND project and identify constraints on scientific claims. Q-LEAN second: avoid unnecessary instrumentation and gates while identifying genuinely necessary correctness tests. Then audit the code for concrete correctness, MPI/OpenMP, Fortran interfaces and compiler problems, rank consensus, environment handling, missing coverage, and risks to unchanged paths. This opt-in experiment is not yet approved as production-valid. You have only the text below and no repository access: explicitly identify assumptions. Do not claim code was run. Fable reviewed a candidate reset/append design, conditional on tests; below is its complete review and the actual implementation/test diff. Flag any difference or unsound assumptions. Existing project completion scope is a justified galaxy-formation effective model with declared approximations and accounting; no dust or RT is part of this RAR comparison.

## Previous design review

# Fable follow-up review: reset/append split of `kill_tree_fine` (G434)

**Verdict:** I found no counterexample to the candidate in the excerpts, and it repairs the defect in my earlier three-call sequence. I cannot establish correctness from the excerpts alone, because five routine bodies it depends on are not shown. A limited implementation in an isolated build is warranted, conditional on the source checks and tests below.

**Basis:** I reviewed only the excerpts in your message and did not open the tree. Statements about `make_tree_fine`, `fill_comm`, `empty_comm`, `merge_tree_fine` and the `kjhan_*` routines rest on stock RAMSES semantics and are marked as assumptions.

## Q-GOAL

The candidate serves the LCDM arm of the comparison. It removes the level-1 funnel without touching the QUMOND sink-source path or any level at or above `levelmin`.

**Withdrawn sequence.** You are right. Lines 497–511 zero every active and reception list at `ilevel+1` unconditionally, so a second unmodified call orphans whatever the first call descended. The orphaned slots stay allocated but unreachable, which is a silent mass loss.

**Why the candidate holds, from the code shown.**
- **Reset timing.** The reset at level L clears only level L+1. At that moment nothing live sits at L+1, because the append at L−1 writes into L. Exactly one reset per level precedes all insertions.
- **Append semantics.** `add_list` appends at the tail when `numbp>0` (lines 19–25). Both the generic `kill_tree` path and `kill_tree_grid_relink` go through `add_list`, so skipping the reset is sufficient.
- **Fast relink.** It clears the parent and re-adds every particle to a child or back to the parent. A second pass over a parent holding leftovers plus arrivals is well defined, and leftovers are simply re-tested.
- **Multi-hop descent.** A particle shipped at level L descends one level in the append pass. The reset pass at L+1 then continues it locally, and it is shipped again only if it rests in a reception grid with no local child.
- **Funnel removal.** A rank holds the ancestors of its own active grids, so its own-domain particles descend locally before each `virtual_tree_fine` and are never sent below `levelmin`. Only the residual travels.
- **End state versus the current order.** A particle left at L under the new order sits in an active grid whose owner has no local child there, and the current order strands it in the same place. The new order can only do better, assuming a local `son>0` always refers to a globally existing grid.
- **Transition at `levelmin`.** The append at `levelmin−1` fills `levelmin` grids. The unchanged `make`, `virtual`, `kill` at `levelmin` then ships reception residents and resets `levelmin+1`, which is still empty.

**What I cannot establish (verify in source before building).**

| Item | What must be true |
|---|---|
| `fill_comm` | It removes each sent particle from its reception list and frees the slot. Otherwise the append pass descends local copies of particles already sent, which duplicates them. |
| `empty_comm` | It inserts through `add_list` into `emission(icpu,L)%igrid(fp1)`, with no list reset and no fast path that overwrites `headp`. |
| `make_tree_fine` | It tolerates populated reception grids at L and does no reset of its own. |
| `merge_tree_fine` | Whether it zeroes child lists. If not, the first reset is the only thing clearing stale heads, so the append wrapper must never be called without the reset call at the same level. |
| List aliasing | The relink comment mentions "reception/active aliases", which I cannot interpret from the excerpts. Each level-L grid must appear exactly once across `active(L)` and all `reception(:,L)`. A duplicate within one list is a data race in the OpenMP loop at 547–579. |
| Child completeness | Whether the owner of a grid always holds the child of each refined cell. This is unchanged from the current order, but it decides whether anything strands below `levelmin`. |
| Periodic crossing | The bounds tests at 673–674 and 742–743 have no periodic wrap. If `kjhan_create_cloud` leaves a position outside the box, that particle fails the test at level 1 and stays there under either order. |
| Canonical map | If `kjhan_refresh_canonical_sink_map` picks the canonical particle by list position, the new tail order changes the choice. It also runs only when `bondi` is true (line 117). |
| Cloud IDs | Stock RAMSES gives every cloud particle of a sink the same negative id. If that holds here, uniqueness must be keyed on something else. |
| `grow_particle_bundle` | It contains no MPI collective, since the decision at 1100–1104 is rank-local. |

**Other topics you asked about.**
- **MPI call order.** Only `virtual_tree_fine` contains collectives, and its early return uses the global `numbtot`. The new branch must depend only on rank-uniform scalars (`ilevel`, `levelmin`, `qh_mpi`, `qh_sink_sources`), so every rank makes the same calls.
- **Fortran interface.** `kill_tree_fine` is an external procedure with an implicit interface, so it must stay external with the same signature.
  - Put the implementation in a module so `reset_children` is compiler-checked, and have both external wrappers `use` it.
  - Keep the argument mandatory. An optional argument through an implicit interface is undefined behaviour.
- **OpenMP.** Declare the threadprivate commons `/omp_ktf_ptrs/` and `/omp_ktf_thr/` only in the implementation, with identical layout. The per-call allocate and pointer setup is repeated on the second call, so no state carries over. The "children unique per parent" argument still holds for the append pass.
- **Source creation.** The standard path needs every cloud particle in an owner's grid at or above `levelmin` before deposition. Check 2 below tests exactly that.
- **Restart.** Lists are not stored, and `init_tree` rebuilds with its own kill-then-virtual order. A particle stranded or held on a non-owner at output time would be re-homed on restart, so a restart divergence is a detector for it.
- **Level check.** Define "level" as the level of the grid whose list holds the particle. `add_list` does not touch `levelp`.

## Q-LEAN

Add one namelist logical selecting the old or new order, defaulting to old, so both run from one binary. Three 8-rank MPI runs then suffice; a single-rank run exercises none of the exchange and counts only as a serial regression.

**Checks at the existing `after_rebuild` census** (the first three are cheap enough to keep as permanent fatal checks):
1. **Reachability.** Per rank, Σ`numbp` over all local grids equals `npartmax − numbp_free`. In test runs, also walk each list and confirm the count and the `prevp`/`tailp` links. This directly detects the orphaning you found.
2. **Placement.** The all-rank count of particles resident below `levelmin` is zero, and the count resident in any reception grid is zero.
3. **Count.** The global particle count is equal before and after the rebuild.
4. **Exact table (test runs only).** Gather (id or sink-and-cloud index, x, v, m, residence level, owner rank), sort, and compare. Before versus after must be identical in x, v and m, which gives mass and momentum exactly without relying on rank-order-dependent floating-point sums.
5. **Sink counts.** Per sink, the cloud count and the single canonical particle are unchanged across the rebuild.

**Runs.**
1. **G434 failing case** through the first `create_sink` with the new order. Pass if checks 1–3 hold, level-1 migration is near zero and peak slot use stays near the pre-rebuild value.
2. **Old versus new on a reduced case** where the old order fits. One setup covers all the cases:
   - two seeded sinks, one beside an MPI domain boundary and one whose cloud straddles the periodic box edge;
   - a pair placed to merge in the step;
   - an open seed window so a fresh sink forms.

   At `after_rebuild` the check-4 tables from the two orders must match exactly, since the rebuild does no arithmetic. After a full coarse step, expect roundoff-level differences from the changed deposition order, so do not require bitwise equality there.
3. **Restart** of run 2 with the new order for one more step, compared by id with the uninterrupted run at `after_rebuild`.

If run 2 shows any particle below `levelmin` under either order, stop there. That is a tree-completeness or periodic-wrap issue that the append split does not address.


## Implementation and unit-test diff

```diff
commit 5fd0295e6cb86f223330878e161709a33a25fb18
Author: Juhan Kim <kjhan0606@gmail.com>
Date:   Thu Dec 17 08:43:48 2026 +0900

    Add experimental MPI sink tree append rebuild

diff --git a/patch/lagRamses/particle_tree.kjhan.f90 b/patch/lagRamses/particle_tree.kjhan.f90
index 31f778c7..6f7bf1ae 100644
--- a/patch/lagRamses/particle_tree.kjhan.f90
+++ b/patch/lagRamses/particle_tree.kjhan.f90
@@ -460,11 +460,17 @@ end subroutine check_tree
 !################################################################
 !################################################################
 !################################################################
-subroutine kill_tree_fine(ilevel)
+module particle_tree_descend_mod
+  implicit none
+  private
+  public :: kill_tree_fine_impl
+contains
+subroutine kill_tree_fine_impl(ilevel,reset_children)
   use pm_commons
   use amr_commons
   implicit none
-  integer::ilevel
+  integer,intent(in)::ilevel
+  logical,intent(in)::reset_children
   !------------------------------------------------------------------------
   ! This routine sorts particle between ilevel grids and their
   ! ilevel+1 children grids. Particles are disconnected from their parent
@@ -494,7 +500,10 @@ subroutine kill_tree_fine(ilevel)
   if(numbtot(1,ilevel+1)==0)return
   if(verbose)write(*,111)ilevel
 
-  ! Reset all linked lists at level ilevel+1
+  ! Standard calls rebuild the next level from scratch. The optional second
+  ! descent after MPI migration must append to children already populated by
+  ! the first descent, so it must not clear those lists.
+  if(reset_children)then
 !$omp parallel do private(i)
   do i=1,active(ilevel+1)%ngrid
      headp(active(ilevel+1)%igrid(i))=0
@@ -509,6 +518,7 @@ subroutine kill_tree_fine(ilevel)
         numbp(reception(icpu,ilevel+1)%igrid(i))=0
      end do
   end do
+  endif
 
 #ifdef _OPENMP
   !$omp parallel
@@ -622,8 +632,23 @@ subroutine kill_tree_fine(ilevel)
 
 111 format('   Entering kill_tree_fine for level ',I2)
 
+end subroutine kill_tree_fine_impl
+end module particle_tree_descend_mod
+!################################################################
+subroutine kill_tree_fine(ilevel)
+  use particle_tree_descend_mod, only: kill_tree_fine_impl
+  implicit none
+  integer,intent(in)::ilevel
+  call kill_tree_fine_impl(ilevel,.true.)
 end subroutine kill_tree_fine
 !################################################################
+subroutine kill_tree_fine_append(ilevel)
+  use particle_tree_descend_mod, only: kill_tree_fine_impl
+  implicit none
+  integer,intent(in)::ilevel
+  call kill_tree_fine_impl(ilevel,.false.)
+end subroutine kill_tree_fine_append
+!################################################################
 !################################################################
 !################################################################
 !################################################################
diff --git a/patch/lagRamses/sink_particle.kjhan.f90 b/patch/lagRamses/sink_particle.kjhan.f90
index 23a0b397..15e5f9cd 100644
--- a/patch/lagRamses/sink_particle.kjhan.f90
+++ b/patch/lagRamses/sink_particle.kjhan.f90
@@ -22,6 +22,9 @@ subroutine create_sink
   !-------------------------------------------------------------------------------
   ! local constants
   integer::ilevel,ivar,info,icpu,igrid,npartbound,isink,nelvelmax_loc
+  integer::tree_mode,tree_min,tree_max,tree_status
+  logical::tree_append_experiment
+  character(len=32)::tree_env
   real(dp)::dx_min,vol_min,dx,dx_temp
   integer::nx_loc
   real(dp)::t_stage,t_kill_tree,t_rho_star,t_make_sink,t_kill_cloud
@@ -39,6 +42,37 @@ subroutine create_sink
   t_hydro_sync=0d0
   t_final_bondi=0d0
 
+  ! Experimental native-GR ordering is opt-in and must agree on all ranks.
+  ! The QUMOND composite sink path never consults or changes this option.
+  tree_append_experiment=.false.
+  if(.not.use_mond.and..not.qh_sink_sources)then
+     tree_env=''
+     call get_environment_variable('RAR_SINK_TREE_APPEND_REBUILD',tree_env,status=tree_status)
+     tree_mode=0
+     if(tree_status==0.and.len_trim(tree_env)>0)then
+        if(trim(tree_env)=='1')then
+           tree_mode=1
+        else if(trim(tree_env)/='0')then
+           tree_mode=-1
+        endif
+     else if(tree_status<0)then
+        tree_mode=-1
+     endif
+#ifndef WITHOUTMPI
+     call MPI_ALLREDUCE(tree_mode,tree_min,1,MPI_INTEGER,MPI_MIN,MPI_COMM_WORLD,info)
+     call MPI_ALLREDUCE(tree_mode,tree_max,1,MPI_INTEGER,MPI_MAX,MPI_COMM_WORLD,info)
+#else
+     tree_min=tree_mode
+     tree_max=tree_mode
+#endif
+     if(tree_min<0.or.tree_min/=tree_max)then
+        if(myid==1)write(*,*) 'ERROR: inconsistent RAR_SINK_TREE_APPEND_REBUILD'
+        call clean_stop
+     endif
+     tree_append_experiment=tree_mode==1
+     if(tree_append_experiment.and.myid==1)write(*,*) 'RAR_SINK_TREE_APPEND_REBUILD_V1'
+  endif
+
   if(verbose)write(*,*)' Entering create_sink'
   ! Remove particles to finer levels
   t_stage=omp_get_wtime()
@@ -104,10 +138,17 @@ subroutine create_sink
   t_stage=omp_get_wtime()
   do ilevel=1,nlevelmax
      call make_tree_fine(ilevel)
-     ! Receive migrated parents before descending their particles. Receiving
-     ! after kill_tree_fine stranded incoming clouds on coarse MPI levels.
-     call virtual_tree_fine(ilevel)
-     call kill_tree_fine(ilevel)
+     if(tree_append_experiment.and.ilevel<levelmin)then
+        ! Descend locally owned particles before exchange, then descend any
+        ! received parent particles without clearing existing child lists.
+        call kill_tree_fine(ilevel)
+        call virtual_tree_fine(ilevel)
+        call kill_tree_fine_append(ilevel)
+     else
+        ! Preserve the established path, including QUMOND sink clouds.
+        call virtual_tree_fine(ilevel)
+        call kill_tree_fine(ilevel)
+     endif
   end do
   t_tree_rebuild=t_tree_rebuild+omp_get_wtime()-t_stage
   call rar_sink_cloud_census('after_rebuild')
diff --git a/tests/load_balance/test_particle_tree_append.f90 b/tests/load_balance/test_particle_tree_append.f90
new file mode 100644
index 00000000..8d13a6b7
--- /dev/null
+++ b/tests/load_balance/test_particle_tree_append.f90
@@ -0,0 +1,96 @@
+program test_particle_tree_append
+  use amr_parameters
+  use amr_commons
+  use pm_commons
+  use amr_index, only: icell_of
+  implicit none
+  integer::i,mode
+
+  ngridmax=9
+  amr_block_size=ngridmax
+  ncoarse=0
+  nlevelmax=2
+  ncpu=1
+  myid=1
+  boxlen=1.0d0
+  allocate(xg(ngridmax,ndim),son(twotondim*ngridmax))
+  allocate(xp(4,ndim),headp(ngridmax),tailp(ngridmax),numbp(ngridmax))
+  allocate(nextp(4),prevp(4))
+  allocate(numbtot(1,2),active(2),reception(1,2))
+  numbtot(1,1)=1
+  numbtot(1,2)=8
+  active(1)%ngrid=1
+  active(2)%ngrid=8
+  allocate(active(1)%igrid(1),active(2)%igrid(8))
+  active(1)%igrid=(/1/)
+  active(2)%igrid=(/2,3,4,5,6,7,8,9/)
+  reception(1,1)%ngrid=0
+  reception(1,2)%ngrid=0
+  xg=0.5d0
+  son=0
+  do i=1,twotondim
+     son(icell_of(1,i))=i+1
+  end do
+
+  do mode=0,1
+     particle_tree_fast_relink=mode==1
+     particle_tree_fast_relink_maxlevel=4
+     headp=0
+     tailp=0
+     numbp=0
+     nextp=0
+     prevp=0
+     xp=0.25d0
+     xp(3,1)=0.75d0
+
+     ! A stale child list is discarded only by the first normal descent.
+     headp(2)=4
+     tailp(2)=4
+     numbp(2)=1
+     headp(1)=1
+     tailp(1)=1
+     numbp(1)=1
+     call kill_tree_fine(1)
+     call assert_list('first child after reset',2,(/1/),1)
+     call assert_list('parent after first descent',1,(/0/),0)
+
+     ! Model particles 2 and 3 arriving from MPI on the parent. Particle 2
+     ! shares an already populated child and particle 3 uses another child.
+     headp(1)=2
+     tailp(1)=3
+     numbp(1)=2
+     nextp(2)=3
+     prevp(2)=0
+     nextp(3)=0
+     prevp(3)=2
+     call kill_tree_fine_append(1)
+     call assert_list('child preserved and appended',2,(/1,2/),2)
+     call assert_list('second child receives particle',3,(/3/),1)
+     call assert_list('parent after append descent',1,(/0/),0)
+     if(sum(numbp)/=3)error stop 'particle count changed'
+  end do
+  write(*,*) 'PASS: reset and append particle-tree descent'
+
+contains
+  subroutine assert_list(label,grid,expected,nexpected)
+    character(len=*),intent(in)::label
+    integer,intent(in)::grid,nexpected
+    integer,dimension(:),intent(in)::expected
+    integer::j,ip,last
+    if(numbp(grid)/=nexpected)then
+       write(*,*) trim(label),' count ',numbp(grid),' expected ',nexpected
+       error stop 1
+    endif
+    ip=headp(grid)
+    last=0
+    do j=1,nexpected
+       if(ip/=expected(j).or.prevp(ip)/=last)then
+          write(*,*) trim(label),' broken link at ',j
+          error stop 1
+       endif
+       last=ip
+       ip=nextp(ip)
+    enddo
+    if(ip/=0.or.tailp(grid)/=last)error stop 'bad list terminator'
+  end subroutine assert_list
+end program test_particle_tree_append

```
