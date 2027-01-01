# Star formation conditions in the G451 output at redshift 39

Grammar job 1918661 read the QUMOND output from writer 1910324.
It verified the writer's artifacts and the HDF5 checksum while
scanning the native cells. The analysis finished in 12 seconds
on two CPUs, with a peak RSS of 180,204 KiB. The
[batch script](../../tools/g451_z39_birth_coverage.sbatch) ran from
revision f8ac4396d1629382a667194338e7c7c546f41187. The
[accounting](accounting.psv) and [registration](submission.psv)
record the active analysis jobs. Job 1918662 follows the verified
Lambda CDM writer 1913267 for comparison at the same redshift.

None of the 48,640,530 AMR leaf cells exceeds the star formation
density threshold of 2.46376 per cubic centimetre. The counts
also record zero stars, births, and sinks. The global maximum
hydrogen number density is 0.02596 per cubic centimetre, 1.05 per
cent of the threshold. We evaluate hydrogen number density using
the fixed hydrogen mass fraction in the star formation routine.
The [volume census](birth_coverage.json) records the four
combinations of position and tracer fraction.

The maximum is in the same level-8 cell as in the
[redshift-48.982 output](../g451_sf_coverage_1884299). The cell
lies outside the initial Group 451 region and has zero tracer
mass fraction. The proper peak density falls from 0.03561 to
0.02596 per cubic centimetre between the two outputs, while
the ratio to the cosmic mean increases from 1.48 to 2.11.
The counts describe the resolved mesh at each saved time.

The [density table](birth_density_requirements.psv) also gives
the minimum gas density required to supply one stellar event.
For finest initial level L and a level-20 cell, the gas-depletion
cap gives a minimum of 0.2 times 8 to the power (20 minus L)
times the mean hydrogen number density. This uses a stellar
event mass of one tenth the mean gas mass in an initial finest-level
cell and a per-step cap of half the gas mass. At redshift 39 the
cap requires 41,335 and 5,167 hydrogen nuclei per cubic centimetre
for level-12 and level-13 inputs, respectively. The density
threshold and the mass needed to supply a stellar event both
enter the birth criterion.
