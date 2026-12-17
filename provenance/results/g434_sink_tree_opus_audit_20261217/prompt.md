# Audit of bounded particle-tree MPI verification instrumentation

Answer Q-GOAL first: does this work advance the approved Lambda CDM versus QUMOND cosmological galaxy project, with stellar and AGN feedback, metal enrichment and cooling/heating but no dust or ray tracing? Q-LEAN second: identify unnecessary additional gates or instrumentation. Then review the actual Fortran and Python code for defects, false passes or false failures, possible effects on normal runs, MPI/list/free-list semantics, lost data, type/format/reproducibility, and the correctness and limits of the stated inference. These are read-only excerpts, no tools or repository access; do not infer that you ran tests. Source revision 384e9d51 is the previously audited opt-in tree ordering and the attached diff adds diagnostic functionality and comparisons. The Fortran executable uses 3D double precision. The live particles were gathered to level 1 just before the before-stage audit; upper-level list heads can be stale at that moment and are reset during the rebuild. `remove_free` advances only the head and does not fix its prevp field. Particle type 0=DM, 1=star, 2=sink cloud; sink cloud IDs are not unique. The run fixture has 960 DM particles, up to 38 stars and 2109 cloud particles; 1 and 8 MPI ranks, one loaded sink, no snapshot. This is not production validation.

## Build and fixture results

{
  "cases": {
    "r1_old": [
      {
        "sequence": 1,
        "particles_by_type": {
          "0": 960,
          "2": 2109
        },
        "exact_before_after": true
      },
      {
        "sequence": 2,
        "particles_by_type": {
          "0": 960,
          "1": 38,
          "2": 2109
        },
        "exact_before_after": true
      }
    ],
    "r1_new": [
      {
        "sequence": 1,
        "particles_by_type": {
          "0": 960,
          "2": 2109
        },
        "exact_before_after": true
      },
      {
        "sequence": 2,
        "particles_by_type": {
          "0": 960,
          "1": 38,
          "2": 2109
        },
        "exact_before_after": true
      }
    ],
    "r8_old": [
      {
        "sequence": 1,
        "particles_by_type": {
          "0": 960,
          "2": 2109
        },
        "exact_before_after": true
      },
      {
        "sequence": 2,
        "particles_by_type": {
          "0": 960,
          "1": 38,
          "2": 2109
        },
        "exact_before_after": true
      }
    ],
    "r8_new": [
      {
        "sequence": 1,
        "particles_by_type": {
          "0": 960,
          "2": 2109
        },
        "exact_before_after": true
      },
      {
        "sequence": 2,
        "particles_by_type": {
          "0": 960,
          "1": 38,
          "2": 2109
        },
        "exact_before_after": true
      }
    ]
  },
  "limitations": [
    "No assertion yet on minimum residence level or reception ownership.",
    "Exact equality is only across a rebuild within each run.",
    "The fixture has one loaded sink; no fresh seeding, merging, periodic-boundary case or restart."
  ]
}


## Changes since prior audit

```diff
diff --git a/patch/lagRamses/sink_particle.kjhan.f90 b/patch/lagRamses/sink_particle.kjhan.f90
index 0f799e22..01591c2f 100644
--- a/patch/lagRamses/sink_particle.kjhan.f90
+++ b/patch/lagRamses/sink_particle.kjhan.f90
@@ -140,6 +140,7 @@ subroutine create_sink
   t_create_cloud=t_create_cloud+omp_get_wtime()-t_stage
 
   call rar_sink_cloud_census('before_rebuild')
+  call rar_sink_tree_audit('before')
 
   ! Scatter particle to the grid
   t_stage=omp_get_wtime()
@@ -160,6 +161,7 @@ subroutine create_sink
   end do
   t_tree_rebuild=t_tree_rebuild+omp_get_wtime()-t_stage
   call rar_sink_cloud_census('after_rebuild')
+  call rar_sink_tree_audit('after')
 
   ! Tree migration changes local particle slots. The pre-migration map used
   ! for coordinate synchronization cannot be used for Bondi sampling.
@@ -8396,3 +8398,108 @@ subroutine rar_sink_cloud_census(stage)
   enddo
   deallocate(seen_grid,seen_part)
 end subroutine rar_sink_cloud_census
+
+
+! Test-only per-rank audit. Bounded to small fixtures because it writes every
+! live particle and allocates slot bitmaps. The values are transferred as bits
+! so a rebuild can be compared exactly even when MPI changes the slot/rank.
+subroutine rar_sink_tree_audit(stage)
+  use amr_commons
+  use pm_commons
+  implicit none
+#ifndef WITHOUTMPI
+  include 'mpif.h'
+#endif
+  character(len=*),intent(in)::stage
+  character(len=8)::env
+  character(len=64)::filename
+  integer,save::sequence=0
+  integer::status,unit,lev,cpu,grid,g,part,j,last,errors,dupgrid,duppart
+  integer::listed,free_seen,nfree_errors,info,k
+  integer(i8b)::bits(7)
+  logical,allocatable::seen_grid(:),seen_part(:),seen_free(:)
+  env=''
+  call get_environment_variable('RAR_SINK_TREE_AUDIT',env,status=status)
+  if(status/=0.or.trim(env)/='1')return
+  if(npartmax>1000000)then
+     write(*,*) 'ERROR: RAR_SINK_TREE_AUDIT is restricted to small fixtures'
+#ifndef WITHOUTMPI
+     call MPI_ABORT(MPI_COMM_WORLD,2,info)
+#endif
+     error stop 2
+  endif
+  if(stage=='before')sequence=sequence+1
+  write(filename,'(a,i8.8,a)') 'sink_tree_audit_rank',myid,'.txt'
+  open(newunit=unit,file=trim(filename),status='unknown',position='append',action='write',iostat=status)
+  if(status/=0)then
+#ifndef WITHOUTMPI
+     call MPI_ABORT(MPI_COMM_WORLD,2,info)
+#endif
+     error stop 2
+  endif
+  allocate(seen_grid(size(numbp)),seen_part(npartmax),seen_free(npartmax))
+  seen_grid=.false.;seen_part=.false.;seen_free=.false.
+  errors=0;dupgrid=0;duppart=0;listed=0
+  do lev=1,nlevelmax
+     ! merge_tree_fine has gathered live particles to level 1 but leaves
+     ! stale child heads until the subsequent rebuilding reset.
+     if(stage=='before'.and.lev>1)cycle
+     do cpu=1,ncpu
+        grid=headl(cpu,lev)
+        do g=1,numbl(cpu,lev)
+           if(grid<1.or.grid>size(numbp))then
+              errors=errors+1
+              exit
+           endif
+           if(seen_grid(grid))then
+              dupgrid=dupgrid+1
+           else
+              seen_grid(grid)=.true.
+              part=headp(grid);last=0
+              if(numbp(grid)<0)errors=errors+1
+              do j=1,numbp(grid)
+                 if(part<1.or.part>npartmax)then
+                    errors=errors+1
+                    exit
+                 endif
+                 if(seen_part(part))duppart=duppart+1
+                 seen_part(part)=.true.
+                 if(prevp(part)/=last)errors=errors+1
+                 listed=listed+1
+                 do k=1,3
+                    bits(k)=transfer(xp(part,k),0_i8b)
+                    bits(k+3)=transfer(vp(part,k),0_i8b)
+                 enddo
+                 bits(7)=transfer(mp(part),0_i8b)
+                 write(unit,'(a,1x,i0,1x,a,1x,12(i0,1x))') &
+                      'P',sequence,trim(stage),lev,cpu,part,idp(part),int(ptypep(part)),bits
+                 last=part
+                 part=nextp(part)
+              enddo
+              if(part/=0.or.tailp(grid)/=last)errors=errors+1
+           endif
+           grid=next(grid)
+        enddo
+     enddo
+  enddo
+  free_seen=0;nfree_errors=0;part=headp_free;last=0
+  do j=1,numbp_free
+     if(part<1.or.part>npartmax)then
+        nfree_errors=nfree_errors+1
+        exit
+     endif
+     if(seen_free(part).or.seen_part(part))nfree_errors=nfree_errors+1
+     seen_free(part)=.true.
+     free_seen=free_seen+1
+     last=part
+     part=nextp(part)
+  enddo
+  ! remove_free advances only the free-list head; prevp of its new head
+  ! may legitimately be stale. Forward reachability and overlap are decisive.
+  if(part/=0)nfree_errors=nfree_errors+1
+  if(numbp_free>0.and.tailp_free/=last)nfree_errors=nfree_errors+1
+  write(unit,'(a,1x,i0,1x,a,1x,9(i0,1x))') &
+       'S',sequence,trim(stage),myid,npartmax,numbp_free,listed,free_seen,errors,dupgrid,duppart,nfree_errors
+  close(unit)
+  deallocate(seen_grid,seen_part,seen_free)
+end subroutine rar_sink_tree_audit
diff --git a/provenance/tools/g434_sink_tree_audit.py b/provenance/tools/g434_sink_tree_audit.py
new file mode 100644
index 00000000..4f55889e
--- /dev/null
+++ b/provenance/tools/g434_sink_tree_audit.py
@@ -0,0 +1,82 @@
+"""Compare per-rank particle-tree audit records from a small MPI fixture."""
+from collections import Counter, defaultdict
+from pathlib import Path
+import json
+import re
+import struct
+import sys
+
+root=Path(sys.argv[1])
+allcases={}
+after_records={}
+comparisons={}
+for case in ('r1_old','r1_new','r8_old','r8_new'):
+    expected_ranks=int(case[1:case.index('_')])
+    files=sorted((root/case).glob('sink_tree_audit_rank*.txt'))
+    if len(files)!=expected_ranks:
+        raise ValueError(f'{case}: expected {expected_ranks} per-rank files, got {len(files)}')
+    records=defaultdict(list)
+    summaries=defaultdict(dict)
+    misplaced=Counter()
+    deck=(root/case/'effective.nml').read_text()
+    matches=re.findall(r"(?im)^\s*levelmin\s*=\s*(\d+)\s*$",deck)
+    if len(matches)!=1: raise ValueError(f"{case}: missing unique levelmin")
+    levelmin=int(matches[0])
+    for path in files:
+        rank_from_name=int(path.stem[-8:])
+        for line in path.read_text().splitlines():
+            fields=line.split()
+            if not fields: continue
+            if fields[0]=='P':
+                if len(fields)!=15: raise ValueError(f'{path}: malformed particle record')
+                seq=int(fields[1]); stage=fields[2]
+                lev,owner,slot,ident,kind=map(int,fields[3:8])
+                bits=tuple(map(int,fields[8:15]))
+                records[seq,stage].append((ident,kind,*bits))
+                if stage=='after' and (lev<levelmin or owner!=rank_from_name):
+                    misplaced[seq]+=1
+            elif fields[0]=='S':
+                if len(fields)!=12: raise ValueError(f'{path}: malformed summary')
+                seq=int(fields[1]);stage=fields[2]
+                rank,capacity,nfree,listed,free_seen,errors,dupgrid,duppart,free_errors=map(int,fields[3:])
+                if rank in summaries[seq,stage]: raise ValueError('Repeated rank summary')
+                if errors or dupgrid or duppart or free_errors:
+                    raise ValueError(f'{case} {seq} {stage} rank {rank}: list errors {errors,dupgrid,duppart,free_errors}')
+                if free_seen!=nfree or listed+nfree!=capacity:
+                    raise ValueError(f'{case} {seq} {stage} rank {rank}: free/reachable mismatch')
+                summaries[seq,stage][rank]=listed
+            else:
+                raise ValueError(f'{path}: unknown record')
+    seqs=sorted({seq for seq,stage in summaries})
+    if not seqs: raise ValueError(f'{case}: no rebuild records')
+    cases=[]
+    for seq in seqs:
+        for stage in ('before','after'):
+            if set(summaries[seq,stage])!=set(range(1,expected_ranks+1)):
+                raise ValueError(f'{case} {seq} {stage}: incomplete ranks')
+            if len(records[seq,stage])!=sum(summaries[seq,stage].values()):
+                raise ValueError(f'{case} {seq} {stage}: particle record count mismatch')
+        if misplaced[seq]: raise ValueError(f"{case} {seq}: {misplaced[seq]} particles below levelmin or in reception")
+        before=Counter(records[seq,'before']);after=Counter(records[seq,'after'])
+        after_records[case,seq]=after
+        if before!=after:
+            raise ValueError(f'{case} {seq}: lost={sum((before-after).values())}, added={sum((after-before).values())}')
+        counts=Counter(record[1] for record in records[seq,'after'])
+        for kind in (0,1):
+            ids=[record[0] for record in records[seq,'after'] if record[1]==kind]
+            if len(ids)!=len(set(ids)): raise ValueError(f'{case} {seq}: duplicate type-{kind} IDs')
+        cases.append({'sequence':seq,'particles_by_type':dict(sorted(counts.items())),'exact_before_after':True,'below_levelmin_or_reception':misplaced[seq]})
+    allcases[case]=cases
+for nr in (1,8):
+    for seq in sorted({s for case,s in after_records if case==f'r{nr}_old'}):
+        old=after_records[f'r{nr}_old',seq];new=after_records[f'r{nr}_new',seq]
+        def particles(counter):
+            return {(rec[1],rec[0]):tuple(struct.unpack('=d',struct.pack('=q',b))[0] for b in rec[2:])
+                    for rec,count in counter.items() if rec[1] in (0,1) and count==1}
+        a,b=particles(old),particles(new)
+        if set(a)!=set(b): raise ValueError(f'r{nr} sequence {seq}: DM/star IDs differ across modes')
+        diffs=[max((abs(a[k][i]-b[k][i]) for k in a),default=0.) for i in range(7)]
+        comparisons[f'r{nr}_sequence{seq}']={'dm_star_count':len(a),'max_abs_position_code':max(diffs[:3]),
+                                            'max_abs_velocity_code':max(diffs[3:6]),'max_abs_mass_code':diffs[6],
+                                            'exact_multiset_match_all_types':old==new}
+print(json.dumps({'cases':allcases,'old_new_comparisons':comparisons,'limitations':['Exact equality across each rebuild is within a run; later full-step old/new values need not be bitwise equal.', 'The fixture has one loaded sink; no fresh seeding, merging, periodic-boundary case or restart.']},indent=2))
diff --git a/provenance/tools/g434_sink_tree_audit.sbatch b/provenance/tools/g434_sink_tree_audit.sbatch
new file mode 100644
index 00000000..e5b769f7
--- /dev/null
+++ b/provenance/tools/g434_sink_tree_audit.sbatch
@@ -0,0 +1,82 @@
+#!/bin/bash
+#SBATCH --job-name=rar-sink-tree-audit
+#SBATCH --partition=normal
+#SBATCH --nodes=1
+#SBATCH --ntasks=8
+#SBATCH --cpus-per-task=1
+#SBATCH --mem=8G
+#SBATCH --time=01:00:00
+#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_tree_audit_%j.out
+#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_tree_audit_%j.err
+set -Eeuo pipefail
+umask 077
+ulimit -c 0
+base=/gpfs/kjhan/RAR_QUMOND
+repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
+revision=${1:?Pass committed smoke-test revision}
+build_id=${2:?Pass validated build job ID}
+[[ $build_id =~ ^[0-9]+$ ]]
+build=$base/builds/g434_sink_append_$build_id
+donor=$base/runs/g434_popiii_steps_1752410
+test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
+cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_sink_tree_audit.sbatch")
+(cd "$build"; grep -Fxq SINK_APPEND_BUILD_AND_UNIT_VERIFIED COMPLETE; sha256sum --strict --status -c artifacts.sha256)
+(cd "$donor"; echo '154c6256b9ed3062ca71617510d95cfcb5c6c8e3498fa425b5c17b05f542d0d7  inputs.sha256' | sha256sum --strict --status -c; sha256sum --strict --status -c inputs.sha256)
+free=$(df -B1 --output=avail "$base" | tail -1)
+test "$free" -gt 2147483648
+root=$base/runs/g434_sink_tree_audit_${SLURM_JOB_ID:?}
+mkdir "$root"
+cd "$root"
+trap 'touch FAILED' ERR
+cp "$0" job.sbatch
+printf 'smoke_revision=%s\nbuild_revision=%s\n' "$revision" "$(cat "$build/revision.txt")" > revisions.txt
+cp "$build/ramses_final3d" .
+cp -r "$donor"/{ic3,ic4,ssp} .
+cp "$donor/allow/effective.nml" parent.nml
+git -C "$repo" show "$revision:provenance/tools/lcdm_g434_seed_pair.py" > prepare.py
+git -C "$repo" show "$revision:provenance/tools/g434_sink_tree_audit.py" > analyze.py
+python3 -EB prepare.py > effective_paths.txt
+for ranks in 1 8; do
+  for mode in old new; do
+    mkdir "r${ranks}_${mode}"
+    cp off/{effective.nml,ic_sink} "r${ranks}_${mode}/"
+    sed -i "s/^ nstepmax=4$/ nstepmax=0/" "r${ranks}_${mode}/effective.nml"
+    grep -Fxq " nstepmax=0" "r${ranks}_${mode}/effective.nml"
+  done
+done
+printf 'Controlled z=49 CDM+gas loaded-BH smoke, old/new order, 1 and 8 ranks; initial step only (nstepmax=0). noutput=1 aout=1.1 tout=1d100 foutput=fbackup=1000000000. No planned snapshots or backups; free bytes=%s; reserve 2 GiB. Not a production or ownership validation.\n' "$free" > output_policy.txt
+sha256sum job.sbatch revisions.txt ramses_final3d output_policy.txt parent.nml prepare.py analyze.py ssp/* ic*/ic_* r*/effective.nml r*/ic_sink > inputs.sha256
+module purge
+module load intel/tbb/2022.3 intel/compiler-rt/2025.3.0 intel/umf/1.0.2
+module load intel/compiler/2025.3.0 intel/mpi/2021.17
+export LD_LIBRARY_PATH=/home/kjhan/local/hdf5/lib:/home/kjhan/local/lib:${LD_LIBRARY_PATH:-}
+export I_MPI_FABRICS=shm I_MPI_PMI_LIBRARY=/usr/lib64/libpmi2.so
+export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
+export RAR_COOLING_FRW_INTEGRAL=1 RAR_COOLING_LEVEL_SUMMARY=1 RAR_AMR_MAP_DIAGNOSTICS=1
+export RAR_STELLAR_BIRTH_LEDGER=1 RAR_STELLAR_COMMIT_LEDGER=1 RAR_GLOBAL_INVENTORY=1
+export RAR_SINK_POSITION_LEDGER=1 RAR_SINK_ACCRETION_LEDGER=1 RAR_AGN_COMMIT_LEDGER=1
+export RAR_SINK_TREE_AUDIT=1
+export PHASE0_STELLAR_ENRICHMENT=1 PHASE0_YIELD_TABLE="$root/ssp/phase0_yields.dat"
+export PHASE0_SNIA_RUNTIME_CONTRACT="$root/ssp/snia_effective_ssp_runtime.nml"
+for ranks in 1 8; do
+  for mode in old new; do
+    export RAR_SINK_TREE_APPEND_REBUILD=0
+    [[ $mode == new ]] && export RAR_SINK_TREE_APPEND_REBUILD=1
+    status=0
+    (cd "r${ranks}_${mode}"; srun --mpi=pmi2 --nodes=1 --ntasks="$ranks" --cpus-per-task=1 --cpu-bind=cores ../ramses_final3d effective.nml > run.log 2>&1) || status=$?
+    printf '%s\n' "$status" > "r${ranks}_${mode}/srun.status"
+    test "$status" = 0
+    grep -Fq 'Sink IC loaded: added=1' "r${ranks}_${mode}/run.log"
+    grep -Fq 'Run completed' "r${ranks}_${mode}/run.log"
+    grep -Fq 'FFT direct solve DONE' "r${ranks}_${mode}/run.log"
+    grep -Fq 'RAR_SINK_CENSUS_V1after_rebuild' "r${ranks}_${mode}/run.log"
+    grep -Fq RAR_SINK_TREE_APPEND_MODE_V1 "r${ranks}_${mode}/run.log"
+    if [[ $mode == new ]]; then grep -Fq RAR_SINK_TREE_APPEND_REBUILD_V1 "r${ranks}_${mode}/run.log"; fi
+    if grep -Eiq 'failed to converge|ERROR:|FATAL:|NaN/Inf detected|Too many iterations in solve_cooling' "r${ranks}_${mode}/run.log"; then exit 1; fi
+  done
+done
+sha256sum --strict --status -c inputs.sha256
+test -z "$(find . -type d \( -name 'output_*' -o -name 'backup_*' \))"
+python3 -EB analyze.py . > audit_summary.json
+sha256sum inputs.sha256 audit_summary.json r*/run.log r*/srun.status r*/sink_tree_audit_rank*.txt > artifacts.sha256
+printf '%s\n' 'SINK_TREE_SMALL_FIXTURE_AUDIT_VERIFIED_NOT_PRODUCTION' > COMPLETE
diff --git a/provenance/tools/g434_sink_tree_reanalysis.sbatch b/provenance/tools/g434_sink_tree_reanalysis.sbatch
new file mode 100644
index 00000000..1f671fef
--- /dev/null
+++ b/provenance/tools/g434_sink_tree_reanalysis.sbatch
@@ -0,0 +1,32 @@
+#!/bin/bash
+#SBATCH --job-name=rar-sink-tree-read
+#SBATCH --partition=normal
+#SBATCH --nodes=1
+#SBATCH --ntasks=1
+#SBATCH --cpus-per-task=1
+#SBATCH --mem=2G
+#SBATCH --time=00:05:00
+#SBATCH --output=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_tree_read_%j.out
+#SBATCH --error=/gpfs/kjhan/RAR_QUMOND/logs/g434_sink_tree_read_%j.err
+set -Eeuo pipefail
+umask 077
+repo=/home/kjhan/BackUP/rar/build/rar_qumond_amr_history_20261107
+base=/gpfs/kjhan/RAR_QUMOND
+source=$base/runs/g434_sink_tree_audit_1766855
+revision=${1:?Pass committed revision}
+test "$(git -C "$repo" rev-parse --verify "$revision^{commit}")" = "$revision"
+cmp "$0" <(git -C "$repo" show "$revision:provenance/tools/g434_sink_tree_reanalysis.sbatch")
+(cd "$source"; grep -Fxq SINK_TREE_SMALL_FIXTURE_AUDIT_VERIFIED_NOT_PRODUCTION COMPLETE; sha256sum --strict --status -c artifacts.sha256; sha256sum --strict --status -c inputs.sha256)
+root=$base/runs/g434_sink_tree_read_${SLURM_JOB_ID:?}
+mkdir "$root"
+cd "$root"
+trap 'touch FAILED' ERR
+cp "$0" job.sbatch
+printf '%s\n' "$revision" > revision.txt
+git -C "$repo" show "$revision:provenance/tools/g434_sink_tree_audit.py" > analyze.py
+printf 'Reads existing per-rank small-fixture particle tables; no simulation, snapshots or backups.\n' > output_policy.txt
+sha256sum job.sbatch revision.txt analyze.py output_policy.txt > inputs.sha256
+python3 -EB analyze.py "$source" > summary.json
+sha256sum --strict --status -c inputs.sha256
+sha256sum inputs.sha256 summary.json > artifacts.sha256
+printf '%s\n' SINK_TREE_REANALYSIS_VERIFIED_NOT_PRODUCTION > COMPLETE

```
