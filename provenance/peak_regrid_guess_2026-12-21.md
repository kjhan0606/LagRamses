# Initial guesses after QUMOND mesh changes

At l_PP [the measured work](peak_segment_recovery_2026-12-19.md)
rose when refinement changed the mesh. The original implementation
invalidates both time levels of the potential and starts the next
Newtonian solve from zero. The second solve starts from the new
Newtonian potential. A temporal extrapolation on the old mesh would
be unsafe because grid addresses can be reused.

## Design and reference

Revision 59f6b7e1 adds an opt-in initial vector for each potential.
With RAR_QUMOND_REGRID_GUESS=1 we compare the level and all three
grid coordinates with their saved values before using the old
solution. A match can include a parent whose children have just
been removed. Its potential was restricted at publication. A new
oct uses the parent and central differences across its neighbours.
A missing neighbour pair gives zero slope in that direction. An
unmatched base oct starts at zero. Ghosts are exchanged at each
parent level before interpolating the next.

The temporary array uses two double precision values per allocated
cell. Both histories are discarded as before. The solver takes the
initial vectors from the temporary array and frees it before solving.
The operator, source, convergence criterion, force reconstruction
and kick schedule are unchanged. The flag defaults to off. It does
not change a checkpoint or resume the old extrapolation history.

[Build 1796748](results/peak_regrid_build_1796748/) used the verified
objects of Grammar 1793431 with the updated gravity runtime compiled
in a private directory. Both fixed-epoch interface tests passed, with
and without FFT preconditioning. The MPI comparison below tests mesh
changes separately.

## Adaptive MPI comparison

[Grammar 1796760](results/peak_regrid_pair_1796760/comparison.json)
started both runs from the verified L3–L5 drifting gas fixture of
1763138. It used four MPI ranks, 4 GiB each. The two inputs were
`/gpfs/kjhan/RAR_QUMOND/runs/peak_regrid_pair_1796760/cold/effective.nml`
and `/gpfs/kjhan/RAR_QUMOND/runs/peak_regrid_pair_1796760/warm/effective.nml`.
They match the same digest. The test includes stellar feedback, metals,
cooling and UV heating. Sinks, dust and radiation transport were off.
Both runs used eight intervals and the secant predictor. Each had
noutput=1, aout=1.1, tout=1e100 and foutput=fbackup=10⁹. Neither
wrote a snapshot or backup. The diagnostics had an 8 GiB allowance
and GPFS reported 109 TiB free.

Seven changes of mesh occurred in eight steps. The coordinates and
widths matched across all 24 field evaluations. The table gives the
maximum of the volume-weighted relative L2 differences at each time.

| Quantity | Maximum |
|---|---:|
| Source density | 3.81e-16 |
| Newtonian potential | 9.02e-11 |
| QUMOND potential | 1.31e-10 |
| Phantom density | 5.68e-10 |
| Acceleration | 2.11e-10 |

Both residual maxima were below 9.55e-10. The initial vector did
not reduce work. The sum of iterations changed from 338 to 339
overall and from 102 to 103 after mesh changes. Total times in
the rank-zero reports were 18.558 and 19.425 seconds. These include
field exports. A single pair does not establish a timing difference.
Do not enable this option for the production trajectory on this basis.

## Paired solves in the original l_PP zoom

The small fixture grew from 1016 to 6560 and then to 26825 leaves in
two updates. In contrast, the original l_PP run at step 182 changed
from 47607589 to 47607211 leaves. These are net changes. They do not
count all new octs. The question is whether starting from the earlier
solution saves iterations on a deep hierarchy with smaller changes.

[Grammar 1796781](results/peak_regrid_shadow_1796781/) relinked
the original l_PP build 1776581 (458ee76b) with only a private
[diagnostic modification](tools/peak_regrid_shadow.py). This avoids
using the later stellar and sink changes from the small comparison.
The fixed-epoch tests passed at two base resolutions for both FFT
settings. The diagnostic uses exactly the initial-vector construction
from 59f6b7e1. At a mesh change the original solves run first.
The additional solves use the same post-remap density and compare
accelerations over every leaf. Only the first solution is published.
The time ratio includes the preparation of the new initial vectors.
It measures these two solves and force reconstruction, not a full step.
The order is fixed and the second solve may benefit from warm caches.

Grammar 1796797 uses 8e977f02 with 16 MPI ranks, 20 GiB per rank and
a six-hour cap. Its input is
`/gpfs/kjhan/RAR_QUMOND/runs/peak_regrid_l14_1796797/effective.nml`
(SHA-256 a487c0fd8e27c1e2b7d1f66baf9d66742f6bfde2bbc13e90fd20cfc5a11068b2).
The job restores step 160 from 1789254 and runs through update 183.
It preserves the stellar, AGN, metal, cooling and UV prescriptions
with dust and radiation transport off. The settings are nrestart=2,
nstepmax=184, noutput=1, aout=1.1, tout=1e100, foutput=fbackup=10⁹.
No 10–16 GiB dump or backup is due. The budget for diagnostics is
4 GiB with 108 TiB free. At 00:42 KST on 21 December the job had
passed its input checks and was restoring the gas.

The archives use local.sha256 for the compact files and artifacts.sha256
for the full products on Grammar. Executables and unmodified compiler
transcripts remain on GPFS.

## L14 result

[Grammar 1796797](results/peak_regrid_l14_1796797/comparison.json)
completed the 24 updates to a = 0.01199189 and verified both paired
solves. No new snapshot or backup was written. The old solution drove
the gas evolution in both cases.

| Update | Leaves | Original iterations | Remapped iterations | Relative force L2 difference | Original seconds | Remap and solve seconds |
|---|---:|---:|---:|---:|---:|---:|
| 182 | 47,607,211 | 78 + 76 | 8 + 7 | 1.88 × 10⁻¹¹ | 598.88 | 64.83 |
| 183 | 47,604,901 | 78 + 76 | 22 + 21 | 1.67 × 10⁻¹¹ | 598.21 | 167.85 |

The time for the two repeated calculations including remapping was
19.44 per cent of the original solver time. All reported relative
residuals were below 10⁻⁹. The reduction applies to the measured solver
work after two mesh changes. It cannot be extrapolated to a full
evolution or to other machines. Neither solve fed the remapped result
into the next update. A test that advances the remapped solution must
check accumulated differences before any production change.

## Propagation through ten changes of mesh

[Build 1797546](results/peak_warm_build_1797546/) passed the two
fixed-epoch tests with and without FFT preconditioning. It used the
objects and gas physics of 1776581. The [build script](tools/peak_warm_build.sbatch)
moves the declaration of the temporary array next to saved_gas in
the older runtime and applies the other three hunks of 59f6b7e1
without fuzz. There is no second diagnostic solve. Both potentials
start from the remapped values after each change of mesh.

Grammar 1797554 uses 0ba51fc7 and restarts from output 2 of 1789254
for updates 160–191. The reference consists of the first 14780 lines
of the rank-zero log of 1789313, cut before the next update
(SHA-256 0c10cc2e094f1d2525f79e4ffb9cdc64ae294d854a86a31ac6c683d0deb8fe2e).
At launch the reference included ten mesh changes and 75 published
fields. The [comparison](tools/peak_warm_l14.py) checks the sequence
of leaf counts and epochs, all 19 volume integrals of the gas variables,
the particle and sink inventory, both residuals and the flux balance.
It counts the work in the first solve on each new mesh separately from
the work across all solves. Equal global integrals and leaf counts
cannot establish agreement in every cell.

The audited input is
`/gpfs/kjhan/RAR_QUMOND/runs/peak_warm_l14_1797554/effective.nml`
(SHA-256 8fbec66886fbe6544326b88d67522f8d9e4c0f60dcc7478acbe243a4a8c8b4a6).
Only nstepmax changes from 184 to 192 relative to 1796797.
No dump or backup is due. The allowance for logs is 4 GiB with
102 TiB free at launch. The cap is eight hours for 16 MPI ranks at
20 GiB each. The production trajectory and recovery jobs are unchanged.
The job was released at 03:18 KST on 21 December and was queued at 03:19.

Grammar 1797554 completed in 4 h 1 min with no new dump. Across ten
successive mesh changes the remapped initial guess reduced the number
of post-remesh iterations from 1540 to 395. Across all 32 updates the
iteration count fell by 34.0%. The measured time for the ten updates
with mesh changes fell from 3.52 h to 2.04 h. The maximum relative
difference in the integrated gas energy was below 4.45 × 10⁻¹⁶.
The full-physics parent run 1793734 independently shows the same
cost mechanism when its mesh begins to change at step 249. Both
Poisson solves there reach their 1e−9 relative residual tolerance.
See the [evolved comparison](results/peak_warm_l14_1797554/) and the
[per-solve breakdown and matched timings](results/q_regrid_work_1804414/).
