# G451 synchronous hydrodynamics from z = 1 to 0

[Grammar job 1926928](accounting.psv) evaluated a conditional cost
model. The [table](cost.csv) describes just the last interval. No
simulation was launched. The two speeds used for timing are wall
seconds per coarse step on Grammar. They come from 12 recent updates
of [ΛCDM 1923828](live.json) and the 12-step estimate from
[QUMOND 1913546](rates.json). Measured costs are 74.97 s on 32 ranks
and 130.18 s on 64 ranks. These different models and node placements
cannot measure parallel scaling.

## Why the early rate is insufficient

The original ΛCDM extrapolation assumed nearly constant increments in
log scale factor. The expansion limit sets an upper bound on a step.
Both [ΛCDM](l.nml) and [QUMOND](q.nml) set nsubcycle to one on every
level. A single fine cell can therefore shorten the global step.
The [object digests](objects.sha256) link the two readers to the
corresponding objects from builds peak_morton_1791971 and
peak_morton_1793072. In patch/lagRamses, amr_step.jaehyun.f90 copies
the fine step to the parent, newdt_fine.kjhan.f90 calls courant_fine,
and godunov_utils.kjhan.f90 computes the signal speed in cmpdt.
The CPU routine in patch/cuRamses/courant_fine.kjhan.f90 calls cmpdt.

Let W be the sum of the three absolute peculiar velocity components
and three times the effective sound speed, in physical km/s. At level
L the proper cell width is a B / 2^L for comoving box size B. Neglecting
the acceleration term gives the optimistic Courant step 0.4 a B / (2^L W).
For a persistent limiting cell population with constant W and L, the
continuous estimate for the number of steps over z = 1 to 0 is

    N = 2^L W / (0.4 H0 B) integral[0,1] dz / E(z)
    E(z)^2 = Omega_m (1+z)^3 + Omega_k (1+z)^2 + Omega_Lambda.

The header conversion gives H0 B = a unit_l / unit_t in velocity units.
[The calculation](cost.py) checks both headers, two analytic integrals
and quadrature convergence. The estimate excludes gravity, particle
and expansion limits, which can further shorten the step. W is an
assumed signal speed. It does not measure the disc rotation speed.
Whether either model reaches level 20 and how long it stays there
remain unknown. Level 20 is the configured stellar birth level.

| W (km/s) at level 20 | ΛCDM steps | ΛCDM days | QUMOND steps | QUMOND days |
| ---: | ---: | ---: | ---: | ---: |
| 30 | 24,055 | 20.9 | 29,603 | 44.6 |
| 100 | 80,183 | 69.6 | 98,677 | 148.7 |
| 300 | 240,548 | 208.7 | 296,030 | 446.0 |

These scenarios hold the early cost per update fixed. They exclude
queues, checkpoint I/O, analysis and retries. Do not add the columns
if both models advance concurrently. The current controller at
2666abff7 allows 1,024 steps for this interval. At W = 100 km/s
the step limit alone would require at least 79 and 97 segments if
unchanged. Those numbers describe a scheduling constraint. No such
segments have been submitted. The controller checks the preceding
rate before releasing a restart. Before the first interval that exceeds
its limits, measure the new rates and test shorter restart intervals.
The QUMOND stage history requires synchronization and CPU FFTW.

## Elapsed time to date

[Slurm accounting](times.psv) covers 16 original G451 production
allocations including four unsuccessful attempts. From the first
submission until the sample at 21:25 KST on 2 January 2027,
[292.20 hours](elapsed.txt) elapsed. During 178.42 hours none of
these allocations was running. This includes dependencies and gaps
between submissions. It cannot be assigned entirely to the queue.
The four unsuccessful attempts used 19.45 job hours, some concurrent
with other jobs. Do not add them to total elapsed time. The tally
excludes earlier setup and independent runs. Recheck with
`python3 -IsB elapsed.py | cmp - elapsed.txt` and
`sha256sum --strict -c artifacts.sha256 inputs.sha256`.
