IMPORTANT: Text-only audit, no tools or filesystem access. Do not request tools. Q-GOAL first: relevance to LCDM/QUMOND galaxy formation with stellar/AGN feedback, metals, cooling, no dust/RT. Q-LEAN second. Then inspect actual diff for correctness, silent model changes, exact HDF5 extent/identity, compilation, Fortran private/public module ABI, MPI consensus, old snapshot limitations, metadata/constant coverage and numerical equivalence. Never imply you ran code. The original existing PopIII-enabled and disabled stellar identity arrays were experimentally equal. The checked reader is supplied below. The new binary should reject old and non-PopIII identities, but we have not yet performed the negative restarts. Existing default restart guards are not relaxed. Full build 1767027 passes an interval split unit test.

## Previous Fable plan review

# Review: bind Pop III source to HDF5 restart identity

**Verdict: approve the identity append with three conditions; keep restart fail-closed in production.** This is based only on the text you pasted; nothing was run or read.

## Q-GOAL
- **Aligned, modestly.** The LCDM/QUMOND comparison needs feedback that cannot silently change across a restart, and Pop III governs the first enrichment in any zero-metallicity start.
- **The identity fix is worth landing on its own.** The Pop III restart rejection is compiled only into `RAR_POPIII` builds. As described, a non-Pop III binary can today resume a Pop III-written fixed-refmap checkpoint with a matching identity.
- **Restart enablement is a separate, lower-priority step.** It matters only once Pop III runs outlast one job allocation.

## Q-LEAN
- **Code:** one tagged append inside `phase0_source_identity`, plus shared `parameter` constants. No new attribute, dataset, hash or module is needed.
- **Tests:** two abort-at-init negatives and one restart equivalence run. Nothing more.

## Findings

**1. Dataset-length check (blocking, must verify).**
- The reader allocates `saved(size(values))` and reads that many elements from offset 0.
- If `hdf5_read_dataset_1d_dp_checked` does not require the stored extent to equal `size(values)`, a non-Pop III binary reads the matching prefix of a new Pop III checkpoint and passes.
- In that case the append protects nothing in that direction, and the same hole exists for whichever conditional tag is currently last.
- If the check is absent, add an explicit extent equality check. That is the one essential addition.

**2. Gating (must verify).**
- Identity is written and compared only when `user_source_model_requested()` is true.
- If the Pop III branch can be active with that false, abort at initialisation; otherwise the append is never exercised.

**3. Coverage of model-affecting constants.** The candidate list is incomplete:
- **Dispatch criterion.** The condition that routes a star to `p3_source` (exact Z=0 or a threshold) is not in the listed values and is the most important omission.
- **Interaction with tag 13.** If the low-Z clamp runs before dispatch, Pop III never fires. Bind the order, or forbid both being active.
- **Literals still in the code.** `10d0` and `100d0` appear in `p3_turnoff` and in the `p3_integral(lo,100d0,…)` call. The exponents `0.35`, `1.35`, `2.35` and the energy `1.2d51` are written out separately. The code must consume the shared constants and derive the exponents from one slope, or the identity records values that are not the consumed ones.
- **Only primitive values.** Do not bind `norm` or other derived quantities; constant folding can differ by compiler.
- **Dimensions.** Add `n_mass`, `n_life` and `n_col` before the flattened tables, since 120×12 flattened is otherwise shape-ambiguous.
- **Algorithm.** The version tag must stand for everything values cannot express, and be bumped when any of it changes:
  - log-log lifetime interpolation;
  - number-weighted linear yield interpolation;
  - terminal-only release into `channel_snii`;
  - columns 1–11 tracked and 12 untracked;
  - the Gyr-to-Myr factor;
  - the `1d-7` and `1d-12` thresholds.
- **Suggested layout:** `[14, version, dims, imf_lo, imf_hi, slope, E_event, Z_dispatch, tables]`, appended last under `#ifdef RAR_POPIII`.

**4. Identity change and old checkpoints.**
- **No capability is lost.** Pop III already rejects restart, so no existing checkpoint was resumable by a Pop III build.
- **The 44 MB checkpoint.** A new Pop III build rejects it by length mismatch; confirm a short read returns nonzero status and not garbage. A non-Pop III build will still accept it, and this cannot be fixed without modifying the file. Record that in a sidecar note next to it and leave the file untouched.

**5. Placement versus thread and rank initialisation.**
- **If the `p3_*` tables are module `parameter` arrays:** there is no initialisation order, no thread race, and every rank sees the same values. The identity must reference those same named objects, not copies.
- **If they are filled at runtime:** fill them in `phase0_prepare_sources`, outside any OpenMP region, before the identity call.
- **Position in the function:** append after the `high_mass_ready` check. Position does not otherwise matter, because the comparison is exact.

**6. Identity is necessary, not sufficient, for restart.**
- `p3_source` is stateless in `(birth, t0, t1)`, which is good.
- Equivalence still needs per-star birth mass, time and metallicity, the star-formation RNG seed, and `dtold`/`dtnew` to round-trip exactly. The RNG seed is the usual culprit.
- The trial lifts two guards at once, so a failure will need bisecting. That is acceptable for one fixture.
- The adaptive-birth parameters (`rar_birth_cut`, `rar_birth_level`, `mass_cut_refine`, `m_refine`) are bound by no identity. The same-namelist trial cannot detect this, and it blocks any production relaxation of `nrestart/=0`.

**7. Minimal tests.**
- **Negative A:** a non-Pop III binary reading the new fixture checkpoint aborts at initialisation. This tests finding 1.
- **Negative B:** the new Pop III binary reading the old checkpoint aborts. Use a read-only copy.
- **Equivalence:** one continuous run writes the mid checkpoint and the final snapshot; one resumed run writes the final only.
  - That is three snapshots, within the 512 MiB cap.
  - Fix the thread count and require bitwise equality of star IDs and state, gas, sink and budget.
  - It is vacuous unless Z=0 stars exist before the checkpoint and Pop III energy is nonzero in the resumed segment. The checkpoint must fall after first star birth, and the run must extend past about 3 Myr of stellar age. Assert both.
- **Skip:** multi-rank, QUMOND, extra checkpoints and identity unit tests.

**8. Fail-closed versus exact-content identity.**
- These are not alternatives. Fail-closed alone leaves the cross-binary hole in finding 1.
- Land the identity and length check unconditionally.
- Keep both restart rejections as the default, lifted only by an explicit experimental opt-in for this fixture.
- Production relaxation waits on the equivalence pass and on binding the birth parameters.


## Implementation
```diff
commit 3279090d52648aa88a72b68a7b43f8105774c17e
Author: Juhan Kim <kjhan0606@gmail.com>
Date:   Thu Dec 17 10:06:53 2026 +0900

    Bind primordial stellar model to checkpoint identity

diff --git a/patch/lagRamses/rar_popiii.inc b/patch/lagRamses/rar_popiii.inc
index aed00a57..b836bd34 100644
--- a/patch/lagRamses/rar_popiii.inc
+++ b/patch/lagRamses/rar_popiii.inc
@@ -5,12 +5,12 @@
     real(stellar_dp),intent(in)::t_myr
     real(stellar_dp)::w
     integer::i
-    m=100d0
+    m=p3_imf_hi
     if(t_myr<=p3_life_myr(size(p3_life_myr)))return
     do i=2,size(p3_life_myr)
        if(t_myr>=p3_life_myr(i))then
           w=log(t_myr/p3_life_myr(i))/log(p3_life_myr(i-1)/p3_life_myr(i))
-          m=max(10d0,min(100d0,p3_life_mass(i)*(p3_life_mass(i-1)/p3_life_mass(i))**w))
+          m=max(p3_imf_lo,min(p3_imf_hi,p3_life_mass(i)*(p3_life_mass(i-1)/p3_life_mass(i))**w))
           return
        endif
     enddo
@@ -19,7 +19,7 @@
   subroutine p3_integral(lo,hi,gas,events,dead)
     real(stellar_dp),intent(in)::lo,hi
     real(stellar_dp),intent(out)::gas(12),events,dead
-    real(stellar_dp),parameter::norm=(10d0**(-0.35d0)-100d0**(-0.35d0))/0.35d0
+    real(stellar_dp),parameter::norm=(p3_imf_lo**(-p3_mass_exponent)-p3_imf_hi**(-p3_mass_exponent))/p3_mass_exponent
     real(stellar_dp)::a,b,x,y,n,dm,w,h
     integer::i
     gas=0d0
@@ -34,12 +34,12 @@
        ! Integrate 1 and M against M^-2.35. Use a midpoint for narrow
        ! slices to avoid cancellation when the two limits nearly coincide.
        h=(b-a)/a
-       if(h<1d-7)then
-          n=(b-a)*((a+b)*0.5d0)**(-2.35d0)/norm
+       if(h<p3_narrow_limit)then
+          n=(b-a)*((a+b)*0.5d0)**(-p3_midpoint_exponent)/norm
           dm=n*(a+b)*0.5d0
        else
-          n=(a**(-1.35d0)-b**(-1.35d0))/(1.35d0*norm)
-          dm=(a**(-0.35d0)-b**(-0.35d0))/(0.35d0*norm)
+          n=(a**(-p3_number_exponent)-b**(-p3_number_exponent))/(p3_number_exponent*norm)
+          dm=(a**(-p3_mass_exponent)-b**(-p3_mass_exponent))/(p3_mass_exponent*norm)
        endif
        w=(dm-x*n)/(y-x)
        gas=gas+(n-w)*p3_grid(i,:)+w*p3_grid(i+1,:)
@@ -60,14 +60,14 @@
     call clear_source(src)
     call clear_population_ledger(budget)
     if(.not.all(ieee_is_finite([birth,t0,t1])).or.birth<=0.or.t0<0.or.t1<=t0)return
-    lo=p3_turnoff(t1*1000d0)
-    hi=p3_turnoff(t0*1000d0)
+    lo=p3_turnoff(t1*p3_gyr_to_myr)
+    hi=p3_turnoff(t0*p3_gyr_to_myr)
     call p3_integral(lo,hi,gas,n,dm)
-    call p3_integral(lo,100d0,cum,nd,dead)
-    if(any(gas<0).or.any(cum<0).or.sum(gas)>dm.or.sum(cum)>dead.or.dead>1d0+1d-12)return
+    call p3_integral(lo,p3_imf_hi,cum,nd,dead)
+    if(any(gas<0).or.any(cum<0).or.sum(gas)>dm.or.sum(cum)>dead.or.dead>1d0+p3_ledger_tolerance)return
     src%returned_mass=birth*sum(gas)
     src%ejected_mass=birth*gas(1:11)
-    src%energy=birth*n*1.2d51
+    src%energy=birth*n*p3_event_energy
     src%channel_energy(channel_snii)=src%energy
     src%channel_returned_mass(channel_snii)=src%returned_mass
     src%channel_ejected_mass(channel_snii,:)=src%ejected_mass
diff --git a/patch/lagRamses/rar_popiii_constants.inc b/patch/lagRamses/rar_popiii_constants.inc
new file mode 100644
index 00000000..97e8ce08
--- /dev/null
+++ b/patch/lagRamses/rar_popiii_constants.inc
@@ -0,0 +1,5 @@
+! Shared Pop III source parameters; also bound into the checkpoint identity.
+real(stellar_dp),parameter :: p3_imf_lo=10d0, p3_imf_hi=100d0
+real(stellar_dp),parameter :: p3_number_exponent=1.35d0, p3_mass_exponent=0.35d0
+real(stellar_dp),parameter :: p3_midpoint_exponent=2.35d0, p3_event_energy=1.2d51
+real(stellar_dp),parameter :: p3_gyr_to_myr=1000d0, p3_narrow_limit=1d-7, p3_ledger_tolerance=1d-12
diff --git a/patch/lagRamses/stellar_ramses_runtime.f90 b/patch/lagRamses/stellar_ramses_runtime.f90
index 4ecb0b26..adb8e2e3 100644
--- a/patch/lagRamses/stellar_ramses_runtime.f90
+++ b/patch/lagRamses/stellar_ramses_runtime.f90
@@ -84,6 +84,10 @@ module stellar_ramses_runtime
 #if defined(SNRT) || defined(DUST_LIVE) || defined(STELLAR_RADIOACTIVE) || defined(USE_CUDA)
 #error RAR_POPIII requires a CPU thermal-only build
 #endif
+! These primitive constants are both consumed by the source algorithm and
+! recorded in the HDF5 source identity. Increment the algorithm version if
+! interpolation, channel assignment, dispatch, or accounting semantics change.
+#include "rar_popiii_constants.inc"
 #include "rar_popiii_data.inc"
 #endif
   real(stellar_dp), parameter :: source_tolerance = 1.0d-10
@@ -220,6 +224,15 @@ contains
     loaded_yield_table_path = ''
     loaded_yield_table_rows = 0
     snia_runtime_contract_initialized = .false.
+#ifdef RAR_POPIII
+    ! The checkpoint identity mechanism is defined for the user-selected
+    ! source model. Do not silently run a primordial source without it.
+    if(.not.user_source_model_requested())then
+       ierr=195;initialization_ierr=ierr
+       if(myid==1)write(*,*) 'ERROR: RAR_POPIII requires checkpointed user-selected stellar source identity'
+       return
+    endif
+#endif
     if (enable_snia) then
        call load_snia_runtime_contract(status)
        if (status /= 0) then
@@ -454,6 +467,16 @@ contains
        call radioactive_source_identity(radioactive_values)
        values=[values,12d0,real(iradioactive,stellar_dp),real(iradioactive+1,stellar_dp),radioactive_values]
     endif
+#endif
+#ifdef RAR_POPIII
+    ! Version 1 means exact-Z=0 dispatch, logarithmic lifetime interpolation,
+    ! linear yield interpolation, terminal-only SNII and the 11+1 element map.
+    ! The appended dimensions and consumed values make any model change fail
+    ! closed against old or non-PopIII checkpoint identities.
+    values=[values,14d0,1d0,real(size(p3_mass),stellar_dp),real(size(p3_life_mass),stellar_dp), &
+         real(size(p3_grid,2),stellar_dp),p3_imf_lo,p3_imf_hi,p3_number_exponent,p3_mass_exponent, &
+         p3_midpoint_exponent,p3_event_energy,0d0,p3_gyr_to_myr,p3_narrow_limit,p3_ledger_tolerance, &
+         p3_mass,p3_life_mass,p3_life_myr,reshape(p3_grid,[size(p3_grid)])]
 #endif
   end subroutine phase0_source_identity

diff --git a/provenance/tools/g434_sink_popiii_build.sbatch b/provenance/tools/g434_sink_popiii_build.sbatch
index 49a3c246..c51b6c4d 100644
--- a/provenance/tools/g434_sink_popiii_build.sbatch
+++ b/provenance/tools/g434_sink_popiii_build.sbatch
@@ -31,8 +31,9 @@ trap 'touch FAILED' ERR
 cp "$0" job.sbatch
 printf '%s\n' "$revision" > revision.txt
 mkdir -p patch/lagRamses tests/load_balance
-for f in amr_index.h particle_tree.kjhan.f90 sink_particle.kjhan.f90 stellar_ramses_runtime.f90 rar_popiii.inc; do git -C "$repo" show "$revision:patch/lagRamses/$f" > "patch/lagRamses/$f"; done
+for f in amr_index.h particle_tree.kjhan.f90 sink_particle.kjhan.f90 stellar_ramses_runtime.f90 rar_popiii.inc rar_popiii_constants.inc; do git -C "$repo" show "$revision:patch/lagRamses/$f" > "patch/lagRamses/$f"; done
 git -C "$repo" show "$revision:tests/load_balance/test_particle_tree_append.f90" > tests/load_balance/test_particle_tree_append.f90
+git -C "$repo" show "$revision:provenance/tools/test_rar_popiii.f90" > tests/load_balance/test_rar_popiii.f90
 cmp patch/lagRamses/amr_index.h "$donor/patch/lagRamses/amr_index.h"
 # Runtime source is deliberately recompiled from the recorded revision; the
 # donor source checksum is retained for a reviewer to inspect the difference.
@@ -41,7 +42,9 @@ printf '%s  %s\n' d46cce02e994c87726188a7eee84e8ba7bdf8baaa01bd5c57361759be00c08
 sha256sum "$donor_runtime" > donor_runtime.sha256
 popdata=$base/builds/g434_birth_1752438/source/patch/lagRamses/rar_popiii_data.inc
 printf '%s  %s\n' e8c8a899a64f96af25f8a7d624a754f16f805d1244a1615b9a7fd1e4915ec641 "$popdata" | sha256sum --strict --status -c
-cmp patch/lagRamses/rar_popiii.inc "$base/builds/g434_birth_1752438/source/patch/lagRamses/rar_popiii.inc"
+prior_p3=$base/builds/g434_birth_1752438/source/patch/lagRamses/rar_popiii.inc
+printf '%s  %s\n' 12ce4b06fc3481a8419bd4abdb7d2d623364aea0824da7d86e93aa44447d4b63 "$prior_p3" | sha256sum --strict --status -c
+sha256sum "$prior_p3" >> donor_runtime.sha256
 cp "$popdata" patch/lagRamses/rar_popiii_data.inc
 printf '%s\n' 'Isolated CPU Pop III-enabled build and 1/2-thread linked-list unit checks. No simulation snapshots or backups. Reserve 2 GiB.' > output_policy.txt
 sha256sum job.sbatch revision.txt output_policy.txt donor_runtime.sha256 patch/lagRamses/* tests/load_balance/*.f90 > inputs.sha256
@@ -72,9 +75,10 @@ for unit in ('particle_tree.kjhan','sink_particle.kjhan','stellar_ramses_runtime
     command=flags+extra+['-c','patch/lagRamses/'+unit+'.f90','-o',unit+'.o']
     print(shlex.join(command),flush=True)
     subprocess.run(command,check=True)
-command=flags+['-c','tests/load_balance/test_particle_tree_append.f90','-o','test_particle_tree_append.o']
-print(shlex.join(command),flush=True)
-subprocess.run(command,check=True)
+for name in ('test_particle_tree_append','test_rar_popiii'):
+    command=flags+['-c','tests/load_balance/'+name+'.f90','-o',name+'.o']
+    print(shlex.join(command),flush=True)
+    subprocess.run(command,check=True)
 link=shlex.split(next(x for x in (donor/'build.log').read_text().splitlines() if x.startswith('mpiifx ') and ' -o ramses_final3d ' in x))
 replaced={'particle_tree.kjhan.o','sink_particle.kjhan.o','stellar_ramses_runtime.o'}
 for i,arg in enumerate(link):
@@ -86,21 +90,24 @@ for i,arg in enumerate(link):
 if replaced: raise ValueError('Missing replacement objects: '+repr(replaced))
 print(shlex.join(link),flush=True)
 subprocess.run(link,check=True)
-unit=link.copy()
-for i,arg in enumerate(unit):
-    if Path(arg).name=='ramses.o':
-        unit[i]='test_particle_tree_append.o'
-        break
-else: raise ValueError('Missing RAMSES main object')
-unit[unit.index('-o')+1]='test_particle_tree_append'
-print(shlex.join(unit),flush=True)
-subprocess.run(unit,check=True)
+for name in ('test_particle_tree_append','test_rar_popiii'):
+    unit=link.copy()
+    for i,arg in enumerate(unit):
+        if Path(arg).name=='ramses.o':
+            unit[i]=name+'.o'
+            break
+    else: raise ValueError('Missing RAMSES main object')
+    unit[unit.index('-o')+1]=name
+    print(shlex.join(unit),flush=True)
+    subprocess.run(unit,check=True)
 PY
 for threads in 1 2; do
   OMP_NUM_THREADS=$threads ./test_particle_tree_append > "unit_${threads}.log" 2>&1
   grep -Fq 'PASS: reset and append particle-tree descent' "unit_${threads}.log"
 done
+OMP_NUM_THREADS=1 ./test_rar_popiii > popiii_unit.log 2>&1
+grep -Fq RAR_POPIII_SPLIT_MAX_REL popiii_unit.log
 sha256sum --strict --status -c inputs.sha256
 grep -aFq RAR_POPIII_V1 ramses_final3d
-sha256sum inputs.sha256 compiler.txt build.log ramses_final3d particle_tree.kjhan.o sink_particle.kjhan.o stellar_ramses_runtime.o test_particle_tree_append unit_1.log unit_2.log > artifacts.sha256
+sha256sum inputs.sha256 compiler.txt build.log ramses_final3d particle_tree.kjhan.o sink_particle.kjhan.o stellar_ramses_runtime.o test_particle_tree_append test_rar_popiii unit_1.log unit_2.log popiii_unit.log > artifacts.sha256
 printf '%s\n' SINK_POPIII_BUILD_AND_UNIT_VERIFIED > COMPLETE
diff --git a/provenance/tools/test_rar_popiii.f90 b/provenance/tools/test_rar_popiii.f90
index 9d54e1e4..793b38e8 100644
--- a/provenance/tools/test_rar_popiii.f90
+++ b/provenance/tools/test_rar_popiii.f90
@@ -4,6 +4,7 @@ program test_rar_popiii
   use stellar_enrichment_contract, only: stellar_source_t
   use stellar_population_ledger, only: stellar_population_ledger_t
   implicit none
+#include "rar_popiii_constants.inc"
 #include "rar_popiii_data.inc"
   type(stellar_source_t)::src
   type(stellar_population_ledger_t)::budget

```

## HDF5 identity consumer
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

## Checked reader
```fortran
  subroutine hdf5_read_dataset_1d_dp_checked(grp_id, name, data, nlocal, &
       offset_global, expected_total, status)
    ! Checked counterpart used by restart-critical state.  The historical
    ! helper above intentionally has no status return because many old
    ! callers predate fail-closed restart handling.  Do not use that relaxed
    ! path for serialized stellar release cursors.
    implicit none
    include 'mpif.h'
    integer(HID_T), intent(in) :: grp_id
    character(len=*), intent(in) :: name
    integer, intent(in) :: nlocal
    integer(i8b), intent(in) :: offset_global, expected_total
    real(dp), intent(out) :: data(nlocal)
    integer, intent(out) :: status
    integer(HID_T) :: dset_id, dspace_id, memspace_id, plist_id
    integer(HSIZE_T), dimension(1) :: dims, maxdims, ldims, offset, count
    integer :: ierr, rank
    logical :: have_dset, have_dspace, have_memspace, have_plist

    status = 1
    have_dset = .false.
    have_dspace = .false.
    have_memspace = .false.
    have_plist = .false.

    if(nlocal < 0 .or. offset_global < 0_i8b .or. expected_total < 0_i8b) then
       status = 2
       return
    end if
    if(offset_global > expected_total) then
       status = 3
       return
    end if
    if(int(nlocal, i8b) > expected_total-offset_global) then
       status = 4
       return
    end if

    call h5dopen_f(grp_id, trim(name), dset_id, ierr)
    if(ierr /= 0) then
       status = 10
       goto 900
    end if
    have_dset = .true.
    call h5dget_space_f(dset_id, dspace_id, ierr)
    if(ierr /= 0) then
       status = 11
       goto 900
    end if
    have_dspace = .true.
    call h5sget_simple_extent_ndims_f(dspace_id, rank, ierr)
    if(ierr /= 0 .or. rank /= 1) then
       status = 12
       goto 900
    end if
    call h5sget_simple_extent_dims_f(dspace_id, dims, maxdims, ierr)
    ! HDF5's Fortran wrapper returns the dataspace rank on success (not zero)
    ! and -1 on failure; the dimensions themselves are written to dims.
    if(ierr < 0 .or. ierr /= rank) then
       status = 13
       goto 900
    end if
    if(dims(1) /= expected_total) then
       status = 14
       goto 900
    end if

    offset(1) = int(offset_global, HSIZE_T)
    count(1) = int(nlocal, HSIZE_T)
    if(nlocal > 0) then
       call h5sselect_hyperslab_f(dspace_id, H5S_SELECT_SET_F, offset, count, ierr)
    else
       call h5sselect_none_f(dspace_id, ierr)
    end if
    if(ierr /= 0) then
       status = 20
       goto 900
    end if

    ldims(1) = int(nlocal, HSIZE_T)
    call h5screate_simple_f(1, ldims, memspace_id, ierr)
    if(ierr /= 0) then
       status = 21
       goto 900
    end if
    have_memspace = .true.
    if(nlocal == 0) then
       call h5sselect_none_f(memspace_id, ierr)
       if(ierr /= 0) then
          status = 22
          goto 900
       end if
    end if

    call h5pcreate_f(H5P_DATASET_XFER_F, plist_id, ierr)
    if(ierr /= 0) then
       status = 23
       goto 900
    end if
    have_plist = .true.
    call h5pset_dxpl_mpio_f(plist_id, H5FD_MPIO_COLLECTIVE_F, ierr)
    if(ierr /= 0) then
       status = 24
       goto 900
    end if
    call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, data, ldims, ierr, &
         mem_space_id=memspace_id, file_space_id=dspace_id, xfer_prp=plist_id)
    if(ierr /= 0) then
       status = 25
       goto 900
    end if

    status = 0
900 continue
    if(have_plist) call h5pclose_f(plist_id, ierr)
    if(have_memspace) call h5sclose_f(memspace_id, ierr)
    if(have_dspace) call h5sclose_f(dspace_id, ierr)
    if(have_dset) call h5dclose_f(dset_id, ierr)
  end subroutine hdf5_read_dataset_1d_dp_checked
```
