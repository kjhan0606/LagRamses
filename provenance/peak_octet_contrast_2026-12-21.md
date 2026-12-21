# Local force differences in the two zoom volumes

The enlarged ΛCDM and Newtonian baryon runs reached a = 0.0100022282.
[ΛCDM](results/peak_tier_first_l_1800693/summary.json) initialized
79,708,700 CDM particles, including 51,603,968 at L14. The
[Newtonian control](results/peak_tier_first_n_1800695/summary.json)
used 75,596,823 leaf cells. The initial samples cover 770,560 sites
in each run after removing 35,496 extra ΛCDM buffer sites. The rms
peculiar accelerations over the expanded sample are 4.5330 × 10⁻¹¹
and 2.0333 × 10⁻¹³ m s⁻², respectively. The expanded sample spans
a different volume from the original spherical sample.

## Local comparison at fixed positions

The [overlap measurement](peak_ellipsoid_overlap_2026-12-21.md)
matches 17,568 original groups of eight adjacent L14 cells. In each
group subtract the mean acceleration separately for each model and
zoom. The remaining eight vectors describe relative acceleration
over 90.44 physical pc cell spacings at z = 99. Equal weights here
correspond to equal sampled volumes.

For each model pair, take the rms of their vector difference over
the eight cells in each geometry. Use the smaller of the two rms
values as the local separation. Report the measured change in the
difference vector, and separately the sum of the two individual
rms changes. The triangle inequality makes the sum an upper bound
on the change in the difference across these two realizations.
Report zero separations separately. Count the groups with summed
changes below the local separation, and those below one tenth of
it. These counts describe spatial variation in one realization.
They assign no statistical errors and cannot establish convergence
to an exact solution. In particular the ΛCDM input fluctuations
also change when the zoom changes. Compare QUMOND with Newtonian
gas to isolate the choice of gravity at fixed initial conditions
within each geometry. The [analysis](tools/peak_octet_contrast.py)
keeps the central seven parent cells and the original distance
bands identifiable. The calculation uses existing force samples.

## Execution

The two archived jobs completed without snapshots or backups. Grammar
1800694 recorded the enlarged QUMOND initial solution on 75,596,823
leaf cells. The two Poisson solves used 86 and 91 iterations with
relative residuals of 9.12 × 10⁻¹⁰ and 9.40 × 10⁻¹⁰. The full-box,
volume-weighted rms acceleration in code units was 6.29281524 × 10⁻⁷,
compared with 6.29281482 × 10⁻⁷ in the original sphere. This statistic
weights the large unrefined volume as well as the zoom. It cannot test
force changes near the target on its own.

Grammar 1800787 performs the match at fixed positions after all three
runs pass their checks. Conditional on its success, 1801086 measures
the local contrasts at revision 91c6f171 with one CPU, 16 GiB and a
20-minute limit. It replaces 1801075, which was cancelled before
execution to confine error logs to the new analysis directory.

## Result at z = 99

[QUMOND 1800694](results/peak_tier_first_q_1800694/summary.json) completed
the step in 37 min 39 s including checks. All three runs reached
a = 0.0100022282 without a snapshot or backup. [Job 1800787](results/peak_ellipsoid_overlap_1800787/summary.json)
matched the 140,544 sampled cells. The table gives the rms change in
a vector field across zoom geometries as a percentage of its original
rms. We remove the mean vector in each octet before taking differences.
The central aperture overlaps the depth bands.

| Original region | Octets | QUMOND | Newtonian gas | ΛCDM | QUMOND minus ΛCDM |
|---|---:|---:|---:|---:|---:|
| All | 17,568 | 4.65% | 4.83% | 32.18% | 32.29% |
| Edge (fewer than 2 L13 layers) | 2,349 | 13.00% | 13.19% | 69.00% | 69.10% |
| Interior (at least 16 layers) | 3,915 | 0.0057% | 0.0042% | 5.43% | 5.45% |
| Seven central L8 cells | 3,584 | 0.0060% | 0.0046% | 5.53% | 5.55% |

Across the common sample the ratio of the local QUMOND and Newtonian gas
rms accelerations changes from 24.678 to 24.672. [Job 1801086](results/peak_octet_contrast_1801086/summary.json)
found stronger QUMOND acceleration variations in all 17,568 octets in
both geometries. For this gas-only pair the sum of the individual
changes stays below the gravity-law separation in every octet. The
maximum ratio is 0.3515. In 16,885 octets the ratio lies below 0.1.
All remaining 683 are in the original edge band.

For QUMOND versus ΛCDM the sum of the changes reaches or exceeds the
local model separation in 504 octets. Of those, 496 lie at the original
edge and eight lie in the next band. None lies in the seven central
parent cells. In those central cells the rms change in QUMOND minus
ΛCDM is 5.55% after removing each octet mean, or 1.08% after removing
one mean over the central aperture. The choice of spatial scale matters.

Use the interior for the initial-force comparison and report the edge
separately. The 5.43% ΛCDM interior change warrants checking the
deposited CDM density along with the changed gas inputs before assigning
the difference to the gravity solver. The initial gravity comparison
does not determine gas ancestry, a bound galaxy mass, or a rotation
curve. The independent [gas supply test](peak_initial_mass_capacity_2026-12-21.md)
continues to constrain the volume needed for a galaxy zoom.
