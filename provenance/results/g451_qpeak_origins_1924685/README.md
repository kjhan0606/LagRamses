# Initial gas coverage at the QUMOND parent peak

## Data on hand

We verified the [ΛCDM](../lcdm_peak_l13_ic_1772684/) and
[QUMOND](../qumond_peak_l13_ic_1768731/) initial conditions for the
25 Mpc/h volume on 2 January 2027. The [GPFS check](verified.txt)
covered the 87 and 46 files listed in the two original manifests.
The six white noise files on levels 8 through 13 have identical
digests in the two branches. The six GRAFIC masks agree byte for
byte after the headers. The original [geometry comparison](../lcdm_peak_l13_ic_1772684/matched.json)
records 30,114,000 marked cells at level 13. These counts cover the
initial mesh. They cannot establish the particle count of a galaxy.

The [four-step QUMOND checkpoint](../qumond_peak_l13_checkpoint_1772707/)
also passed the original checksum test. Its 10,216,801,048 bytes describe
an early reader and evolution test. The [effective inputs](settings.txt)
show that this run stopped at level 13 with HLLC. The corresponding
[ΛCDM reader](../lcdm_peak_base_tree_1772772/) allowed level 14.
The original G451 QUMOND run used LLF and allowed level 20 in the
interval from redshift 39 to 29. We leave these runs separate.
No new zoom has been launched at the external peak.

## Why test the original mask

The [coordinate registration](../g451_sf_coverage_1884299/) places the
later gas peak at (190, 234, 38) on the level-8 G451 grid and at
(125, 129, 127) on the independently centred grid. The initial
maximum in the latter frame was at (127, 128, 128). The displacement
of the two maxima need not equal the displacement of any gas parcel.
The peak lies outside the refined G451 footprint.

An earlier [uniform parent calculation](../qumond_peak_l13_ic_1768731/target_selection.json)
advected a passive scalar. At the initial time it marked the 257
cells with centres within four base spacings of the initial peak.
Near redshift 49 that scalar accounted for 90.59% and 53.05% of
the gas within two and four spacings of the later peak.
In the larger aperture 0.76% of the mass was in cells whose
scalar fraction fell outside its physical bounds. We preserve that
limitation. The actual L13 mask has a nominal radius of six spacings.
Neither scalar fraction measures coverage by the L13 mask.

## Grammar measurement

[Job 1924685](admitted.txt) reads the G451 velocity field at redshift
99 and six existing QUMOND outputs through redshift 29. Two CPU
workers read the snapshots. The [batch script](../../tools/g451_qpeak_origins.sbatch)
requests 8 GiB and 20 minutes. There are no new snapshots or backups.
The check uses the [pinned revision](revision.txt).
[Slurm](accounting.psv) reports successful completion in 79 seconds.

At redshift 29 the [reconstructed paths](origins.json) place all sampled
gas within 9.65 proper kpc of the external peak inside the initial mask
at redshift 99. Within 19.29 proper kpc the estimated mass fraction
falls to 84.64%. Finer time and space sampling give 84.64% and 84.57%,
respectively. Using fewer outputs gives 81.27%. The sampling interval
between outputs therefore matters more here than the integration step.
These paths approximate the gas flow on the base grid. They cannot
certify full coverage of the inner aperture. A future zoom targeting
the larger aperture would need a wider initial mask. This test does
not change the G451 target.

The [analysis](../../tools/g451_qpeak_origins.py) sums the gas mass
and momentum on the base grid and interpolates peculiar velocity
in space and in log scale factor. It follows points backwards from
the same two comoving apertures near redshift 49 and at redshift 29.
The velocity in grid spacings per log scale factor is the peculiar
velocity divided by H and the proper cell width. Each cell contributes
its gas mass equally among 64 positions in the main calculation.
We test each inferred starting position against the original scalar
selection and the actual L13 mask after the periodic shift.

Tests vary the number of integration steps per interval from four to
eight, use 512 points per cell or omit alternating intermediate outputs.
Changing the number of points tests quadrature of a coarse field.
It cannot recover velocities below the cell scale. The earlier passive
scalar and the reconstructed paths use different evolutions and slightly
different final redshifts. Their difference helps assess the method. The uncertainty at the later
output remains unknown.

The [six software tests](isolated.txt) cover periodic geometry,
unequal cell weights, the tag and mask selections, and the integration
of uniform and converging flows. From this directory, run
`sha256sum --strict -c bundle.sha256` to check the archived files.
With GPFS access, `bash audit.sh | cmp - verified.txt` also verifies
the original initial conditions and the early checkpoint.

## Scheduling

On 2 January 2027 we [added the debug partition](partitions.txt)
to the eligible Grammar partitions for this 20-minute analysis.
Slurm kept the original job ID, resources, time limit and nice value.
The script reads existing data and writes no simulation snapshots.
