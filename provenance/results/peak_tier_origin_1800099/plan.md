# A nested zoom for the paired baryon and CDM initial conditions

The [plan](peak_tier_plan_2026-12-21.md) fixes two regions around parent
cell (15, 226, 88) in the 100 comoving Mpc/h box at z = 99. Sampling
all 7,153 parent cells at level 14 would require 1,875,116,032 sites
before adding any buffer. Instead we sample this region at level 11
or finer and test the central seven parents at level 14. We chose
the centre from a QUMOND pilot. This selection precludes using it
as an independent observational test.

## Controls

The [lagMUSIC change](https://github.com/kjhan0606/lagMUSIC/commit/b5ad9feea4e263802f7f2bc92b6ea70fcef80965)
allows an intermediate level to grow without increasing the finest
radius. The mask at level n requests children at n+1. A wider level
11 therefore requires extra flags at level 10. The calculation uses
92 cells of padding at level 11 and eight elsewhere.

* [1799973](results/peak_tier_build_1799973/) built lagMUSIC and tested the input parser.
* [1799986](results/peak_tier_ic_1799986/summary.json) reproduced
  all 48 default ΛCDM files byte for byte at levels 6–9. With the
  override, the number of flagged cells increased from 81 to 1,773
  at level 6 and from 408 to 12,067 at level 7. The two finest
  masks covered the same absolute sites as before.
* [1800022](results/peak_tier_check_1800022/summary.json) recovered
  the earlier wide zoom's particle count and interpolation margins.
* [1800048](results/peak_tier_fields_1800048/summary.json) tested
  the gas fields on 377,112 leaf cells. The mean density in each
  box agreed with its input value to within four parts in a trillion.

## Matched initial conditions

The two models share the parent white noise. The gas-only QUMOND
experiment uses a GR baryon transfer function and a Λ background.
The ΛCDM model includes collisionless CDM. The models use their own
transfer functions and velocity factors. The change in grid extent
means that reusing seeds from the older wide run alone cannot establish
identical small-scale modes across the two generations of zooms.

[1800013](results/peak_tier_ic_1800013/summary.json) checked every
field for finite values and required positive gas densities. Both
models have identical white noise files and matching refinement masks
and offsets at each level from 8 through 14.

[1800032](results/peak_tier_check_1800032/summary.json) restored the
translation of the original parent white noise. We evaluated the
ΛCDM displacement and cloud-in-cell interpolation at each sample
site before splitting the finer levels. Level 11 sites that have
children are test locations, not additional particles.

| Region | Level | Locations checked | Missing sites | Displaced centres outside | Incomplete stencils | Minimum spare layers | Incoming coarser particles |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wide | 11 | 3,662,336 | 0 | 0 | 0 | 6 | 0 |
| Central | 14 | 1,835,008 | 0 | 0 | 0 | 10 | 0 |

The largest displacement along one axis was 2.76 cells at level 11
and 9.79 at level 14. The raw finest mask spans 8,993,080 sites.
Applying the ΛCDM buffer rules predicts 9,738,824 L14 CDM particles
and 34,331,326 across all levels. These are estimates before the
lagRamses reader runs. The initial conditions and noise files occupy
11,177,660,632 bytes on Grammar.

## Gas initialization

[1800054](results/peak_tier_fields_1800054/summary.json) prepared
the GRAFIC files for the two readers and checked the mass fractions
plane by plane. Both use zero initial metallicity and mass fractions
of 0.76 for hydrogen and 0.24 for helium in passive fields 1–3.
The ΛCDM refinement mask uses field 13. The QUMOND inputs put
the level divided by 128 in field 13 and the mask in field 14.
The input trees are in
`/gpfs/kjhan/RAR_QUMOND/initial_conditions/peak_tier_fields_1800054/{q,l}`.
They link to the original fields under `peak_tier_ic_1800013`.
Preserve both directories together.

We integrated only leaf cells and counted each parent volume once.
The 32,052,175 leaves span exactly 16,777,216 parent volumes. The
additional composition fields occupy 1,737,299,543 bytes.

| Region | Leaf cells | Gas density / box mean, QUMOND | Gas density / box mean, ΛCDM |
|---|---:|---:|---:|
| Full volume | 32,052,175 | 1.000000000000006 | 1.000000000000130 |
| Wide | 12,685,553 | 1.001308 | 1.014000 |
| Central | 1,835,008 | 1.001327 | 1.040052 |

The table uses each model's expected cosmic mean as the denominator.
The central overdensities differ already at z = 99 even with identical
noise. Any later difference between these runs includes the choice of
transfer functions. A force comparison at fixed baryon density must
use the same mass distribution in both solvers.

## What the initial count means

The [mass calculation](results/peak_r2_capacity_1799602/summary.json)
gives 24,891 solar masses per L14 CDM particle and a mean baryon mass
of 4,619 solar masses per L14 gas cell. One million L14 particles
require about 2.49 × 10¹⁰ solar masses of bound CDM. The gas-only
calculation has no CDM particles. Report its gas mass resolution,
spatial resolution and stellar sampling separately.

The [gas](peak_origin9_2026-12-21.md) and [CDM](peak_idtrace_2026-12-21.md)
histories must establish where the material that reaches each galaxy
originates. Check coarse contamination again at the target redshift.
The initial coverage cannot guarantee coverage during collapse.

These jobs generated and checked inputs only. They wrote no simulation
snapshots or backups. Before interpreting a rotation curve we still
need a native read and force test, a check of QUMOND forces near AMR
boundaries, and a convergence test over the radii used for the RAR.
The intended galaxy runs include star formation, stellar and AGN
feedback, enrichment, cooling and heating. Dust and radiative transfer
remain off.
