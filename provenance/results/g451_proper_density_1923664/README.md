# Physical gas density before the first stars in G451

The [earlier output](../g451_pair_update_1872055/measurements.json)
and the [next output](../g451_pair_update_1890162/measurements.json)
show why gas accumulation needs two measures. In ΛCDM the highest
hydrogen density in tagged gas rises from 1.923 to 2.280 times
the cosmic mean, while its physical value falls from 0.07930 to
0.05480 per cubic centimetre. In QUMOND the maximum changes from
0.9992 to 0.9977 times the mean and from 0.04119 to 0.02398 per
cubic centimetre. These values use the hydrogen fraction in the
stellar prescription. The peak can move between outputs.

## Comparing the same volumes

The [measurement](../../tools/g451_proper_density.py) uses the 2,015
fixed comoving cells from the collisionless parent. For each time
interval we require complete coverage by level 12 or finer in
both zooms at both times. We report excluded parent IDs so that
the two intervals can be compared for changes in coverage.
Each site includes all gas, irrespective of tracer fraction. The
inner sample starts with the 175 parent cells common to five
choices of centre.

For a fixed comoving cube let R be the ratio of final to initial
gas mass. Its physical volume grows by a factor V equal to the
cube of the ratio of expansion factors. The ratio of physical gas
densities is R/V. The counts of sites with R greater than one and
R greater than V answer different questions. We also report the
fraction of the final gas mass in sites that grew denser, and the
number of sites where this happened in both models. A rise at
fixed coordinates can result from gas crossing the boundary.
It does not establish collapse of a given gas parcel.

The analysis [sums leaf masses](../../tools/g451_amr_mass.py) on
the level-12 grid, then groups adjacent sites down to level 8.
It checks each complete parent against the existing gas census
and verifies that merging sites preserves the total mass ratio.
The comparison with the explicit stellar density cut only uses
the gas density averaged over the stated volume. The actual
star formation prescription also requires local refinement to
level 20, enough gas for one event, the tracer and temperature
cuts, and a successful draw.

## Grammar

The [batch job](../../tools/g451_proper_density.sbatch) uses two
CPUs and 4 GiB for up to eight minutes. Each interval reads four
existing snapshots and writes no new ones. The jobs use revision
`897e8123db9e376df037fee8cbd4e9411bf36111`. Job 1923664 compares
redshifts 58.832 and 48.982. Job 1923666 compares redshifts
48.982 and 39 after both 1923664 and the paired analysis 1923299
succeed. Neither job gates a simulation restart.

Check `COMPLETE` for the appropriate stage and verify `artifacts.sha256`,
`parents.sha256`, and `inputs.sha256` in the job directory under
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_proper_density_JOBID` before using
`densities.json`. The [tests](tests.log) use synthetic fields.

## Measurements from redshift 58.832 to 48.982

The [four inputs](parents.sha256) have 2,013 complete parent cubes
in common. Parents 11609546 and 12062538 lack full coverage in
ΛCDM. The [comparison](densities.json) uses 8,245,248 sites in
each model. All 175 inner parents have full coverage. Each proper
volume grew by a factor of 1.71538.

| Region | Model | Sites gaining mass | Mean density ratio in proper units | Largest proper density ratio |
| --- | --- | ---: | ---: | ---: |
| Full | ΛCDM | 4,260,728 | 0.58689 | 0.89668 |
| Full | QUMOND | 0 | 0.58155 | 0.58186 |
| Inner | ΛCDM | 448,882 | 0.59997 | 0.89668 |
| Inner | QUMOND | 0 | 0.58158 | 0.58181 |

No site in either zoom gained enough mass for the physical density
to rise. The result holds for every coarsening through level 8.
The largest ratio compares densities at one fixed location.
Dividing the two maxima from the tagged volumes generally gives a
different answer. Gas flows across the boundaries, so the result
alone cannot establish the history of any individual gas element.

[Job 1923664](accounting.psv) completed in 43 seconds. We verified
the three checksum lists on Grammar. The [independent check](verify.py)
reproduces the mean ratios from earlier parent tables for the shared
sample, checks the level-8 counts, and reconciles the regional totals
on every grid. The earlier tables do not resolve the individual
level-12 sites. Repeat the compact checks in the archive with

```bash
sha256sum --strict -c bundle.sha256 artifacts.sha256 references.sha256
python3 -IsB verify.py | cmp - verified.txt
```

The [second job](registration.txt) still awaits 1923299.
