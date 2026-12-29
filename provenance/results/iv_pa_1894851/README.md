# Position angle errors can mimic a change in radial gas speed

The [DDO 154 disc experiment](../iv_disc_1894638/README.md) produced
larger differences in radial than in azimuthal velocity after 20 Myr.
We tested how much of that radial response could be recovered when
the apparent major axis is uncertain. All results use the same two
128³ adiabatic QUMOND simulations with a sudden external field.
They do not test a change in the history at fixed final field.

## Measurement

We compared a strong field (0.03 a₀) with a weak field (0.003 a₀).
The mean outward velocity difference in the outer three rings
(4.70–5.88 kpc, equal ring weights) is +3.472 km/s in the simulation.
Using the correct geometry, the synthetic spectra yield +2.025 to
+3.053 km/s over the nine combinations of inclination (40°, 60°, 75°)
and beam FWHM (0, 0.5, 1 kpc). The calculations weight emission by
total gas mass. They omit noise and do not model the neutral fraction.

We rotated the assumed sky axes before deprojection, ring selection
and velocity fitting. Each image has one position angle offset at
all radii. We took all combinations of offsets from 0°, ±1°, ±2°
and ±5° within each limit. The control compares two fits to the very
same weak-field image. A common error largely cancels between the two
runs. Independent errors allow rotation to contribute differently
to the fitted radial velocities.

| Maximum offset per image | Common offset, km/s | Separate offsets, km/s | Views allowing zero or a reversal | Views overlapping control |
| --- | ---: | ---: | ---: | ---: |
| 0° | 2.025 to 3.053 | 2.025 to 3.053 | 0/9 | 0/9 |
| 1° | 2.024 to 3.058 | 1.173 to 4.331 | 0/9 | 0/9 |
| 2° | 2.024 to 3.062 | −0.010 to 5.643 | 1/9 | 9/9 |
| 5° | 2.006 to 3.064 | −4.742 to 9.518 | 9/9 | 9/9 |

The ranges span all views. We count overlap separately within each
view when the minimum strong minus weak contrast is at most the
maximum contrast of two weak fits. These envelopes bound the sampled
values. They do not imply that each intermediate value was sampled.
The nine projections share one disc. The counts are neither false
positive rates nor a universal limit on position angle uncertainty.
Independent constraints on the disc orientation and a treatment of
warps are needed before testing this signal with real data.

## Reproduction

Grammar job 1894851 used revision ee54af626. The first attempt
(1894835) stopped because the launching script of the parent had
since changed. The runner now compares with the original revision.
Attempt 1894841 stopped in the synthetic control for a finite annulus.
The final test uses known projected velocities at every pixel. It
checks both pure rotation and the sign and magnitude of leakage
into radial motion. At zero offset the fits reproduce the
[earlier spectra](../iv_spectrum_1894589/spectra_rings.csv)
to within 1e-9 in the fitted velocities.

[Ring fits](rings.csv) · [Contrasts by viewing geometry](contrast.csv) ·
[Summary](summary.json) · [Job script](job.sbatch)
