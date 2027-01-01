# Stellar sampling in the paired G451 zooms

The native code sets the stellar birth rate from the gas properties.
Even when those properties pass all [birth criteria](../g451_refinement_1919291/README.md),
the code still draws an event count. This step matters for the comparison
of gravity models. The same birth efficiency can produce different
stellar populations if the draws depend on the order in which a solver
visits cells or on how many fine steps a cell spends above the threshold.

## A repeated sequence in the original sampler

The [CPU birth routine](../../../patch/lagRamses/star_formation.kjhan.f90)
uses a cell index, level and fine step to initialize
[the generator in both builds](../../../patch/cuRamses/random.f90).
For fixed coordinates and level the step enters only through its low
12 bits after multiplication by an odd integer. Adding 4,096 to the step
leaves all four seed words unchanged. If the Poisson mean also stays
fixed, the draw repeats. The two gravity branches invoke the same CPU
routine, although the physical times of their fine steps can differ.

For a mean \(\lambda\leq10\), the native code proposes at least one
event if the first uniform variate satisfies \(u\geq e^{-\lambda}\).
It reads that variate before advancing the generator. Over 4,096
successive steps the most significant seed word visits each integer
from 0 through 4,095 exactly once. For \(\lambda=10^{-4}\),
\(1-e^{-\lambda}<1/4096\), so only the visit to 4,095 can yield an
event. A cell that misses the event on that visit will keep missing
it under these fixed conditions. Two face neighbours cannot have this
word equal to 4,095 simultaneously because an index increment changes
the word by an odd number modulo 4,096.

For independent draws at this mean, the expected fraction of cells
with no event after 8,192 eligible steps is \(\exp(-0.8192)\), about
44 per cent. This reference assumes that the gas can supply one
stellar particle. The fixed-state calculation isolates the draw.
It does not measure the effect on a galaxy. At the saved
[QUMOND epoch near redshift 39](../g451_z39_birth_coverage_1918661/README.md)
no cell passed the density threshold, so this mechanism cannot explain
the absence of eligible gas there.

## A second sampler and its scope

The optional CPU build flag `RAR_SF_PHILOX` selects
[Philox4x32-10](https://random123.com/papers/random123sc11.pdf).
The [implementation](../../../patch/lagRamses/rar_stellar_seed.inc)
uses the three cell indices and the fine step as the counter. The key
contains the level and a fixed stellar stream identifier. The same
tuple gives the same draw across ranks and gravity builds. The first
47 output bits map to odd states of the existing generator. This
removes the forced 4,096-step repetition. A finite state space still
permits occasional coincident draws. Neither the cosmological initial
phases nor the existing Poisson routine, high-mean Gaussian approximation,
stellar mass, feedback physics or depletion cap changes. The native
birth sweep is serial within each MPI process.

The [small Fortran test](../../tools/test_g451_stellar_seed.f90) passed
the three [known answers](https://github.com/DEShawResearch/random123/blob/main/tests/kat_vectors)
with GNU Fortran 14 and Intel Fortran 2025.3. It checks the order of
the seed words and variation with the fine step, coordinates and level.
The two [production jobs](../g451_l13_first_pair_1915476_1915477/README.md)
and their restarts keep their original executables. Switching a running
branch would change the experiment.

## Native comparison

[Grammar job 1919376](scheduler.txt) uses the [pinned source](revision.txt).
The [batch script](../../tools/g451_stellar_draws.sbatch) verifies the
two sets of object files and links a [fixed-state driver](../../tools/g451_stellar_draws.f90)
in place of the simulation main program. For each model it uses the
original birth object in one executable and recompiles that object
with the optional sampler in the other. Each variant runs on one and
two MPI ranks. Two ranks visit interleaved octs in reverse order.

The driver calls the native sampling routine on an eight-cell cube
along each axis at level 20. Each of the 512 cells has the same
primitive gas state at every call. For each of the two means,
0.0001 and 0.04, one event consumes 40 per cent of the gas, so the
50 per cent cap allows at most one event per step. The two shorter
controls exercise the Gaussian approximation at mean 12 and the
mass veto when one event requires 60 per cent of the gas.

The [analysis](../../tools/g451_stellar_draws.py) checks every low-mean
birth flag against a separate calculation of the first uniform variate.
It compares the full flag sequences and rejected counts across builds
and MPI layouts, then measures repetition in time and coincidences
between neighbours. The sample has no cooling, accretion, dynamical
evolution or checkpoints. It tests the stochastic part of the stellar
source term. Actual stellar populations require the evolving zooms.
The scheduler request is two CPUs, 4 GiB total and ten minutes.
The job writes no simulation dumps or backups.

## Results from the native sampling routine

All eight [runs](accounting.psv) completed. The [flag and mass records](synthetic.sha256)
agree byte for byte across the two builds and the two MPI layouts for
each sampler. The independent calculation reproduced every low-mean
flag. For mean 12 the native routine uses its Gaussian approximation.
The [mass controls](draws.json) record zero accepted particles in
the insufficient-mass case for both samplers.

| Quantity | Mean events per step | Original | Philox | Independent expectation |
| --- | ---: | ---: | ---: | ---: |
| Cells with no event in 8,192 steps | 0.0001 | 304 | 236 | 225.7 |
| Accepted events | 0.0001 | 416 | 382 | 419.4 |
| Accepted events | 0.04 | 164,462 | 164,879 | 164,461.0 |
| Unequal flags at a lag of 4,096 steps | 0.04 | 0 | 158,409 | 158,012.4 |
| Simultaneous births in adjacent cells along x | 0.04 | 0 | 5,672 | 5,642.5 |
| Simultaneous births in adjacent cells along y | 0.04 | 0 | 5,692 | 5,642.5 |
| Simultaneous births in adjacent cells along z | 0.04 | 0 | 5,773 | 5,642.5 |

At mean 0.04, the original sampler reproduced the expected total to
within one event. Yet no two cells sharing a face had events on the
same step. The original highest seed word changes by 2,481, 3,209 or
2,421 modulo 4,096 for one step along x, y or z. The smallest circular
separation is 887, while only 161 consecutive values of that word can
allow a birth at this mean. The exclusion thus follows from the seed
rule. For independent draws the probability of an event in one cell is
\(p=1-\exp(-0.04)\). The cube contains \(7\times8^2\) face pairs per
axis, so the expected count is \(8192\times448p^2\) on each axis.
The comparison counts each face once and excludes the exterior faces.

The alternative sampler removes this forced exclusion and the exact
repetition in this experiment. Neither result establishes independence
for every input or predicts a change in the galaxy's total stellar mass.
The next physical check is to repeat a short evolving gas calculation
with stellar mass return and black holes, including a restart. A change
to the cosmological runs would require a common pre-birth origin and
a recorded choice of sampler for both models.

The [compact manifest](compact.sha256) verifies the local table and logs.
The full [manifest](artifacts.sha256) also refers to the isolated build
on Grammar. The eight temporary packed flag streams were removed after
the checks passed. No G451 snapshots were modified.
