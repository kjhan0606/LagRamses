# Sensitivity to the gas tracer in projected G451-style rotation curves

We compare two velocity weightings in six redshift-zero FIRE-2
galaxies. The projection uses the stellar mass centroid and spin
inside 8 proper kpc. Both fits use gas within a sphere of radius
16 proper kpc, the stored peculiar velocities, and a zero-width
beam. One fit weights by gas mass times the simulated neutral
hydrogen fraction. The other weights by gas mass in particles
with \(T/\mu\leq20{,}000\) K. We treat particles as points for
this comparison of weights and use the G451 radii, inclinations,
and azimuths.

Four galaxies supply 294 of the 864 sightline annuli after
requiring neutral gas to show dominant intrinsic azimuthal
streaming and a resolved fit with the same rotation sense.
The cool-gas selection gives a fit in every accepted case.
The median absolute change in velocity is 0.57 km/s.
At fixed radius and baryonic reference, the median absolute
change in the RAR residual is 0.012 dex. The 90th percentile
is 0.045 dex. Multiple azimuths sample the same gas in each galaxy.

The largest change, 0.764 dex, occurs at 0.25 proper kpc in
m11e. The magnitudes of the fitted velocities are 2.00 and
4.81 km/s, respectively. With only azimuthal motion in the
projection, the neutral-weighted fit gives 2.61 km/s in magnitude
while the intrinsic neutral-weighted azimuthal mean has a
magnitude of 48.90 km/s. The projection strongly suppresses
the circular harmonic in this view even when we use only
azimuthal velocities. The full fits add signed contributions
of +0.62 and −2.45 km/s from non-azimuthal motion under the
two weightings. The RAR residual amplifies the resulting
difference at such low projected speeds.

Grammar job 1912538 read the compact particle and energy
arrays from the six verified inputs in [selection.txt](selection.txt).
The results from 1912522 were reproduced with the azimuthal
components added to each row. The read and fits took 23 seconds
with a peak resident set of about 304 MiB. The initial attempt
1912511 ended at import because the job omitted a Python
dependency. The [results](result.json), [fits](fits.csv), and
[accounting](slurm.psv) record the measured comparison.

The archived CSV uses LF line endings. The [original checksum](original_fits.sha256)
identifies the table produced on Grammar.
