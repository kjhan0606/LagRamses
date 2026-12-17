IMPORTANT: This is a text-only audit. No tools, shell, browser, files, or repository access are available. Do not request or simulate any tool call; do not attempt to locate files. Review only the text below, report limitations, and provide your findings directly. If evidence is insufficient say so.

# Implementation audit: opt-in sub-grid stellar yield lookup

Q-GOAL first: assess alignment with the LCDM/QUMOND galaxy project (stellar/AGN feedback, metals, cooling; no dust or RT). Q-LEAN second: assess whether this introduces unnecessary gates. Then audit the actual implementation for source/ledger integrity, unchanged stored star metallicity, zero and table-minimum cases, invalid configurations, MPI consistency, checkpoint identity and startup guard, Fortran semantics and correctness, and propose a small relevant validation. You have only the supplied excerpts; do not claim you ran code. The policy is opt-in and uncalibrated, no initial abundance floor. Off remains fail-closed. Restart is explicitly refused while the sensitivity mode is enabled. source_identity participates in source consensus and is part of the saved source contract. Exact Z=0 remains the PopIII branch, with its unchanged nrestart/MPI guards. Review the deviation that birth_metallicity is clamped in the transient population object for ALL source uses including SNIa, while zp remains unchanged.

## Prior Fable design review

# Plan review: stellar sources for births with 0 < Z < Zmin

**Verdict:** adopt A as the opt-in, labelled diagnostic, keep C as the default, do not build the linear mixture, and hold B back as a sensitivity variant. A is a bookkeeping-safe continuation of the enriched model, not a physical statement about stars at Z ~ 1e-12. This rests only on the excerpts; nothing was run.

## Q-GOAL
A is aligned as an enabling piece, not a science result. A run from Z=0 gas with `RAR_POPIII` will generically form stars in the numerically diluted fringe of the first ejecta, and today that aborts with 53. Some rule for the interval is therefore a real prerequisite for that configuration.

A behaves as a source-side floor: the yield query sees Zmin while gas chemistry, cooling, `zp` and the initial conditions stay untouched. That keeps the PopIII footprint (about 5×10⁴⁹ erg per Msun, several times an enriched population) as small as possible in the LCDM versus QUMOND differential.

## Q-LEAN
One flag, one clamp, one two-leg job and one extra fixture. Apply the clamp once, where `population%birth_metallicity` is set in `deposit_one_star`, so every downstream consumer sees the same value. Take the clamp value from `table%hm_z` itself, not the literal `1e-11`, because the bracket code compares nodes by exact equality. No new per-particle state is needed: clamped stars remain identifiable afterwards by `zp < Zmin`.

## Evaluation of the candidates

| Candidate | Jump located at | Bookkeeping | Restart | Verdict |
|---|---|---|---|---|
| A, enriched at Zmin | Z = 0⁺ | Unchanged single ledger; SNIa on | No new state | Adopt, opt-in |
| B, primordial below Zmin | Z = Zmin | Coherent; SNIa off | Inherits `nrestart==0`, exit 55 | Sensitivity only |
| Linear mixture | None | Two IMFs, fractional SNIa | Touches restart reconstruction | Reject |
| C, fail-closed | n/a | n/a | n/a | Keep as default |

- **Discontinuity at Z=0:** A does not remove it. Births in untouched gas and births in gas with arbitrarily small contamination differ by a factor of several in supernova energy, and in IMF, return fraction and SNIa. Under A the PopIII domain is "gas never reached by any advected metal", which shrinks at the grid signal speed and so depends on resolution and timestep. B moves the jump to a table edge, which is more robust numerically but equally uncalibrated.
- **Physical calibration:** none for either. Published critical metallicities lie many decades above 1e-11, so stars in this interval are physically closer to B. A's justification is continuity with the model's existing convention of an enriched IMF down to Zmin. A physical transition would be a separate, declared operator decision.
- **Linear mixture:** the cumulative states are linear, so it is formally possible, but each particle would be two populations with different IMFs and lifetimes. SNIa would need fractional scaling in the event count, the available mass and the prior-return reconstruction (codes 73, 74, 83). Linear weighting in Z over this interval has no physical meaning.
- **Mass and element accounting under A:** total mass closes exactly, because the return is debited from the particle. The table returns the Zmin birth pattern rather than the true one, an error of at most Zmin × returned mass, about 1e-9 of the yields. Gas-gain versus transaction budgets are unaffected.
- **Time history:** `zp` is immutable and the clamp is a pure function of it, so the cumulative increments telescope.
- **Restart:** consistent by construction, provided the flag and the table are identical across the checkpoint.

## Smallest tests
1. **Zmin fixture, flag off:** the same fixture with initial Z equal to the lowest table node must complete with no source errors. The interval between Zmin and 2^-26 has never been exercised, and A evaluates at its lower edge.
2. **2^-40 fixture, A on:**
   - It completes with zero PopIII transactions and `zp` bitwise unchanged at 9.094947e-13.
   - Gas plus star mass closes to roundoff, and each element's gas gain equals its summed transactions.
   - Per-particle return per unit `mp0` at equal age matches test 1 to 1e-12 relative.
3. **Restart leg of the same job:** checkpoint mid-run and restart. Per-particle `mp` and `indtab` must match the continuous run within `source_tolerance`.

In the first star-forming run, also record birth mass in the three classes Z=0, 0<Z<Zmin and Z≥Zmin. This is a measurement, not a gate. As a suggested threshold (mine, not derived), if the middle class exceeds about 1% of stellar mass formed, run B as a sensitivity variant or bring the transition to an operator decision.

## Stop conditions
- Test 1 fails: A has no valid evaluation point, so C stands.
- A PopIII transaction occurs for `zp > 0`, or any `zp` is modified.
- Codes 53, 73, 74 or 83 appear with A enabled.
- An element budget mismatch exceeds roundoff.
- The flag or table differs between a checkpoint and its restart.
- A is enabled in a current production binary, or is used to justify changing `zp` or the initial composition.

## Assumptions
- Source code 3 is the provider's domain rejection.
- `zp` is never altered after birth, and star particles do not merge.
- Particle I/O is double precision. In single precision a tiny `zp` could flush to zero and flip the branch on restart; the existing guard would then exit 55 rather than fail silently.
- Other providers (AGB, lifetimes, the SNIa delay-time distribution) accept Zmin, which test 1 verifies.
- Four steps exercise the domain checks but not the full return window.


## Actual diff

```diff
commit a885ed3ca3b6a0d4e8eb441af2b797e9ba05d176
Author: Juhan Kim <kjhan0606@gmail.com>
Date:   Thu Dec 17 09:50:01 2026 +0900

    Add opt-in low-metallicity source lookup diagnostic

diff --git a/patch/lagRamses/stellar_ramses_runtime.f90 b/patch/lagRamses/stellar_ramses_runtime.f90
index 202e12b1..37b69ebd 100644
--- a/patch/lagRamses/stellar_ramses_runtime.f90
+++ b/patch/lagRamses/stellar_ramses_runtime.f90
@@ -94,6 +94,8 @@ module stellar_ramses_runtime
   logical, save :: initialized = .false.
   logical, save :: sources_initialized = .false.
   integer, save :: initialization_ierr = 0
+  logical, save :: lowz_table_floor_enabled = .false.
+  real(stellar_dp), save :: lowz_table_min = 0d0
   character(len=1024), save :: loaded_yield_table_path = ''
   integer, save :: loaded_yield_table_rows = 0
   type(snia_population_realization_t), save :: snia_population
@@ -208,7 +210,8 @@ contains
   subroutine phase0_prepare_sources(ierr)
     integer,intent(out)::ierr
     character(len=1024)::filename
-    integer::status,table_ierr,audit_ierr,coverage_ierr,assignment_ierr
+    integer::status,table_ierr,audit_ierr,coverage_ierr,assignment_ierr,lowz_status
+    character(len=16)::lowz_env
     logical::exists
     ierr=initialization_ierr
     if(sources_initialized.or.ierr/=0)return
@@ -319,6 +322,43 @@ contains
        endif
     endif
 #endif
+    ! Explicit sensitivity-only extrapolation. Preserve the actual gas and
+    ! star metallicities; use the minimum enriched node only for source lookup.
+    ! Until a checkpoint contract is validated, refuse this mode on restart.
+    lowz_env=''
+    call get_environment_variable('RAR_STELLAR_LOWZ_TABLE_FLOOR',lowz_env,status=lowz_status)
+    if(lowz_status<0.or.(lowz_status==0.and.len_trim(lowz_env)>0.and. &
+         trim(lowz_env)/='0'.and.trim(lowz_env)/='1'))then
+       ierr=190;initialization_ierr=ierr
+       if(myid==1)write(*,*) 'ERROR: invalid RAR_STELLAR_LOWZ_TABLE_FLOOR'
+       return
+    endif
+    lowz_table_floor_enabled=lowz_status==0.and.trim(lowz_env)=='1'
+    if(lowz_table_floor_enabled)then
+#ifndef RAR_POPIII
+       ierr=191;initialization_ierr=ierr
+       if(myid==1)write(*,*) 'ERROR: low-Z floor requires the RAR_POPIII build'
+       return
+#endif
+       if(nrestart/=0.or..not.yield_table%high_mass_ready.or..not.allocated(yield_table%hm_z))then
+          ierr=192;initialization_ierr=ierr
+          if(myid==1)write(*,*) 'ERROR: low-Z diagnostic requires a fresh run and high-mass grid'
+          return
+       endif
+       if(size(yield_table%hm_z)==0)then
+          ierr=193;initialization_ierr=ierr
+          if(myid==1)write(*,*) 'ERROR: empty metallicity grid for low-Z diagnostic'
+          return
+       endif
+       lowz_table_min=minval(yield_table%hm_z)
+       if(.not.ieee_is_finite(lowz_table_min).or.lowz_table_min<=0d0)then
+          ierr=194;initialization_ierr=ierr
+          if(myid==1)write(*,*) 'ERROR: invalid metallicity grid for low-Z diagnostic'
+          return
+       endif
+       if(myid==1)write(*,*) 'RAR_LOWZ_TABLE_FLOOR_ENABLED_V1',lowz_table_min
+    endif
+
     sources_initialized=.true.
     loaded_yield_table_path=trim(filename)
     loaded_yield_table_rows=yield_table%n_rows
@@ -384,6 +424,7 @@ contains
          yield_table%hm_mass,yield_table%hm_z,yield_table%hm_age,yield_table%hm_remnant,yield_table%hm_adjustment]
     ! Keep existing exact-Z, SNIa-off checkpoints readable. Extensions bind
     ! the new Z policy and EVERY consumed SNIa contract value, not just labels.
+    if(lowz_table_floor_enabled)values=[values,13d0,1d0,lowz_table_min]
     if(yield_table%high_mass_linear_z)values=[values,2d0,1d0]
     if(yield_table%high_mass_version==4)values=[values,10d0,4d0,real(yield_table%hm_fate,stellar_dp)]
     if(yield_table%high_mass_version==5)values=[values,11d0,5d0, &
@@ -769,6 +810,11 @@ contains
        return
     end if
     population%birth_metallicity = zp(ipart)
+    if(lowz_table_floor_enabled.and.population%birth_metallicity>0d0.and. &
+         population%birth_metallicity<lowz_table_min)then
+       if(myid==1)write(*,*) 'RAR_LOWZ_TABLE_FLOOR_APPLIED_V1',zp(ipart),lowz_table_min
+       population%birth_metallicity=lowz_table_min
+    endif
     population%birth_mass_fraction = 0.0d0
     population%imf_id = default_imf_id
     population%imf_mass_min = configured_imf_mass_min
diff --git a/provenance/tools/g434_sink_popiii_build.sbatch b/provenance/tools/g434_sink_popiii_build.sbatch
index ebdc8a60..fc03d499 100644
--- a/provenance/tools/g434_sink_popiii_build.sbatch
+++ b/provenance/tools/g434_sink_popiii_build.sbatch
@@ -34,13 +34,15 @@ mkdir -p patch/lagRamses tests/load_balance
 for f in amr_index.h particle_tree.kjhan.f90 sink_particle.kjhan.f90 stellar_ramses_runtime.f90 rar_popiii.inc; do git -C "$repo" show "$revision:patch/lagRamses/$f" > "patch/lagRamses/$f"; done
 git -C "$repo" show "$revision:tests/load_balance/test_particle_tree_append.f90" > tests/load_balance/test_particle_tree_append.f90
 cmp patch/lagRamses/amr_index.h "$donor/patch/lagRamses/amr_index.h"
-cmp patch/lagRamses/stellar_ramses_runtime.f90 "$objects/../patch/lagRamses/stellar_ramses_runtime.f90"
+# Runtime source is deliberately recompiled from the recorded revision; the
+# donor source checksum is retained for a reviewer to inspect the difference.
+sha256sum "$objects/../patch/lagRamses/stellar_ramses_runtime.f90" > donor_runtime.sha256
 popdata=$base/builds/g434_birth_1752438/source/patch/lagRamses/rar_popiii_data.inc
 printf '%s  %s\n' e8c8a899a64f96af25f8a7d624a754f16f805d1244a1615b9a7fd1e4915ec641 "$popdata" | sha256sum --strict --status -c
 cmp patch/lagRamses/rar_popiii.inc "$base/builds/g434_birth_1752438/source/patch/lagRamses/rar_popiii.inc"
 cp "$popdata" patch/lagRamses/rar_popiii_data.inc
 printf '%s\n' 'Isolated CPU Pop III-enabled build and 1/2-thread linked-list unit checks. No simulation snapshots or backups. Reserve 2 GiB.' > output_policy.txt
-sha256sum job.sbatch revision.txt output_policy.txt patch/lagRamses/* tests/load_balance/*.f90 > inputs.sha256
+sha256sum job.sbatch revision.txt output_policy.txt donor_runtime.sha256 patch/lagRamses/* tests/load_balance/*.f90 > inputs.sha256
 sha256sum "$module_dir"/{poisson_commons,qumond_composite_runtime}.mod >> inputs.sha256
 module purge
 module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2

```
