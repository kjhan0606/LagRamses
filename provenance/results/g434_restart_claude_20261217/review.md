# Review: LCDM restart gate (job 1767879)

I reviewed only the supplied excerpts and executed nothing.

## Verdict

**Hold the queued continuation, even if the gate passes, until the five checks below clear.** None needs a new simulation. If they clear, a pass is enough to release the run as a physical diagnostic.

- **A pass establishes:** this build can read this checkpoint on eight ranks, recover the global tracer moments and advance without a detected failure.
- **A pass does not establish:** agreement with an uninterrupted run, or correct Pop III behaviour after restart.

The fresh z=99 route is the fallback, not the default, unless check 1 finds a live Pop III guard.

## Prioritized findings

### 1. Pop III after restart: potential release blocker (hypothesis)
- The earlier review says that in a `RAR_POPIII` build, restarted runs skip `p3_source`, leave `source_ierr=5` and abort with code 55. The supplied diff changes `rar_birth_map_valid` and the HDF5 restore, but shows no change to that source branch.
- **The checkpoint need not contain Pop III stars for this to matter.** `nrestart` stays positive for the whole continuation, so a Z=0 star born after restart could hit the same guard.
- z≈86 to z≈66 spans roughly 10 Myr for a standard cosmology, which is long enough for massive Pop III stars to form and die. This assumes the target is near z=66, as the "QUMOND z66 job" message suggests.
- A six-step gate with no eligible source event passes without testing this.
- I cannot tell whether this binary defines `RAR_POPIII`, whether the guard remains, or whether such stars occur.

### 2. `nlevelmax_part` may be unset (hypothesis)
- The earlier review reports that it is saved and restored only under `qh_evolve`, while `init_cosmo` is skipped on restart. Nothing in this diff addresses that.
- It matters only if the LCDM path reads it after restart. An incorrect value could change physics without failing any gate check.

### 3. The gate may resume fewer than six steps (hypothesis)
- The runner sets `steps=6` and `nstepmax=$steps`, then checks for `Main step=[[:space:]]*6 `.
- If `nstepmax` is an absolute coarse-step limit, as in stock RAMSES, a checkpoint at step *k* gets only about 6−*k* new steps. The marker shows the final step number, not the number of steps resumed.
- The same applies to `steps=128`: the continuation could stop before its target epoch.

### 4. The parent checkpoint could be overwritten (hypothesis, severe if true)
- `output_00001/data_00001.h5` is a symlink to the original. If the output counter restarts at 1, the continuation could write through it.
- The gate writes no snapshot, so it cannot test this. `test -L` would still pass after a write-through, and the parent checksum would reveal the damage only afterwards.

### 5. Tracer moments are not distribution identity (definite limitation)
- The check is `assert_allclose(native,[total,low,high],rtol=1.e-8,atol=1.e-12)`. Moving tracer between equal-volume cells can preserve the total, and the extrema can also survive.
- Small fine-level errors can fall below tolerance. A level-13 cell occupies about 1.8e-12 of the box.
- The check covers owned leaf cells only. It does not test split cells, ghost cells or which cells exceed `rar_birth_cut`.
- It is still useful: it runs before evolution, uses the native restored state, and catches missing data and many scaling or ownership errors.
- A scalar-only permutation seems unlikely if slot 18 shares the density loader's indexing. I would not rebuild solely for this.
- If you rebuild anyway, add per-level tracer mass, mass above `rar_birth_cut`, and a hash keyed on level, cell position, `uold_1` and `uold_18`.

### 6. Saved physics configuration is not shown to match (definite gap in the excerpts)
- The runner hashes `effective.nml`, which records it but does not compare it with the parent. The target mode checks the gate's parent and build ID, but no shown line compares its physics settings with the gate's.
- The `PHASE0_*` and `RAR_SINK_TREE_*` environment variables also need comparison. A namelist diff alone misses them.

### 7. Proper time is probably a small risk (hypothesis)
- The earlier review says the non-composite path reconstructs `texp` rather than saving it. Roundoff differences should be minor, but a systematic offset would shift ages computed as `texp - tpp`.
- The gate does not print or compare `texp`. Compare it if already logged; otherwise, record this as untested.

### 8. MPI evidence is limited to this layout
- The saved-Hilbert marker and `--ranks 8` support restoration at the same rank count. They do not establish rank-count independence or correct later load balancing.
- `--expected-cdm 75559226` checks a total. It does not verify particle IDs, positions, velocities or stellar properties.

## What the gate can support

| Claim | Supported by a pass? |
|---|---|
| The checkpoint loads with the patched binary on eight ranks | Yes |
| Global tracer mass and extrema are recovered | Yes, within tolerance |
| The tracer is identical cell by cell | No |
| Restarted and continuous solutions agree | No |
| Pop III sources work after restart | Only if the log shows such an event |
| A new snapshot can be written safely after restart | No |
| QUMOND restart, galaxy or RAR validity | No |

## Is the fresh route preferable?

- **Use it if the Pop III guard is live** and you do not want to patch and gate again. It also avoids the `nlevelmax_part` and `texp` restart questions.
- **Otherwise, continue from the checkpoint.** A fresh run repeats z=99 to z=85.87, and later long runs will probably need restarts anyway.
- **If you run it for another reason,** use it as the missing reference: compare its time steps, star counts and target snapshot with the resumed run.

## Least expensive decisive next step

Hold the continuation, then make these checks against the exact source and preprocessor flags used for the build:

1. **Pop III:** find every `nrestart` condition affecting `p3_source`, `source_ierr` or adaptive birth. A live guard in a `RAR_POPIII` build means **do not release**.
2. **`nlevelmax_part`:** list its readers and assignments. An LCDM read without a restart assignment means **do not release**.
3. **Logs:** find the checkpoint's coarse step and count the steps actually resumed. Check that `t`, `aexp`, `dt`, star count and any printed energies continue sensibly from the parent log. At least one complete resumed step is essential. Confirm that 128 is enough to reach the target.
4. **Configuration:** diff the parent, gate and continuation namelists and exported variables. Allow only restart, output and stopping controls to differ.
5. **Checkpoint safety:** make the parent HDF5 file read-only, and confirm that the next output number is 2.

**Decision:** if all five clear and the gate passes, release the continuation. Label its result "restart continuity not verified against a continuous reference." If check 1 or 2 fails, either fix the code and repeat the gate or use the fresh route. More steps of the current gate would not resolve either problem.
