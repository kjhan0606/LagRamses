# Physical expansion of the gas at the two zoom sites

An overdensity can grow while the gas still expands in physical
coordinates. For the cells in a comoving sphere at a single epoch,
let r and v denote proper position and peculiar velocity relative to
the gas centre of mass and its mean velocity. Both means use the cell
masses m. We evaluate

    C = −Σ m r·v / (H Σ m |r|²).

The instantaneous rate of change of the rms radius of these gas
elements, divided by their rms radius, is H(1 − C). We verify the
identity independently by inserting the total velocity Hr + v.
The test follows from differentiating the second moment for the
material present at that instant. A fixed sphere at a later epoch
can contain different gas. A positive C below one indicates slower
expansion than the background. Only C above one implies contraction
of this second moment. It does not imply that the gas is bound.
The estimator discards bulk motion and is insensitive to rigid
rotation. A synthetic test includes translation, rotation,
inhomogeneous masses, uniform compression and expansion.

The [reader](tools/peak_z9_flow.py) reconstructs the 256³ grid from
oct coordinates and verifies that each cell occurs once. The centres
are the [six pilot positions](results/peak_reference_zoom_1781057/pilot.tsv)
and the [existing catalogue](results/peak_zoom_sites_1774962/catalog.tsv).
The 54 QUMOND peaks, 13,610 ΛCDM peaks and 8,192 random positions are
different selections from a single box. The pilots are members of the
catalogue. The apertures can overlap. Counts are descriptive, with
no assumption of independent samples. Radii of two and four grid
spacings correspond to 0.78125 and 1.5625 comoving Mpc/h in the
simulation convention and include 33 and 257 cells, respectively.

The first check (1797643) stopped on a 0.184 per cent difference
between the length inferred from a standard Mpc and the length
recorded by lagRamses. The linked patch/cuRamses/units.f90 defines
one Mpc as 3.08 × 10²⁴ cm in both the length and time units. With
the same conversion in the Hubble rate the discrepancy cancels.
We check both units directly and require that the Hubble velocity
across a cell divided by the velocity unit equals a² E(a)/256,
where E(a)² = Ω_m/a³ + Ω_k/a² + Ω_Λ. The two backgrounds have
different values of H at the same scale factor.

## Paired parents at z = 48.98

[Grammar 1797653](results/peak_z9_flow_1797653/summary.json) used 711bac14.
All 24 density contrasts matched the [earlier measurements](results/peak_reference_aperture_evolution_1790291/apertures.csv)
at six positions, two radii and in both cosmologies. The following
table gives the fractional rate of change of the gas rms radius
divided by H(a) in the corresponding background. The Hubble rates
differ by a factor of 2.53 at this epoch, so these ratios do not
compare velocities in km/s.

| Position | Comoving radius (Mpc/h) | QUMOND | ΛCDM |
|---|---:|---:|---:|
| l_PP | 0.78125 | 0.99521 | 0.94185 |
| q_PP | 0.78125 | 0.99342 | 0.96454 |
| l_PP | 1.56250 | 0.99522 | 0.97212 |
| q_PP | 1.56250 | 0.99346 | 0.99018 |

At l_PP the mean density contrasts inside the smaller radius were
0.00475 and 0.12786 in QUMOND and ΛCDM. At q_PP they were 0.00542 and
0.06952. The gas was overdense and the peculiar velocities opposed
expansion in both models at both positions. The gas still expanded.

In the smaller spheres, 15 of 54 QUMOND peaks, 7,037 of 13,610 ΛCDM
peaks and 2,227 of 8,192 random sites gave C > 0 in both calculations.
None of the three samples had C > 1 in either model at either radius.
The highest C across the samples at two cells was 0.0720 for QUMOND
and 0.1715 for ΛCDM. Smaller structures could contract inside these
volumes. Both positions remain pilot sites. These measurements give
no evidence of a bound galaxy or a resolved rotation curve.

## Tests at z ≃ 9

Grammar 1797659 depends on the full 1,448-interval reduction 1797637.
It compares the two QUMOND calculations at identical spatial positions
to quantify numerical sensitivity only. The earlier failed calculation
cannot serve as the QUMOND input to the science comparison. Job
1797660 requires the matched growth measurement 1795175 and checks
the 24 density contrasts again before comparing expansion. Both use
711bac14 and read existing outputs only.

[Grammar 1797659](results/peak_z9_flow_1797659/summary.json) read the
verified QUMOND output at a = 0.10003091600665112. At two cells
the density contrasts were 0.208 at l_PP and 0.901 at q_PP.
The physical expansion rates divided by H were 0.840 and 0.356.
At four cells they were 0.840 and 0.337. Thus q_PP was expanding
more slowly relative to the background at both radii. The mean
density contrast there was slightly larger in the wider sphere
(0.924). Slower expansion alone does not establish central collapse.

The difference between the failed and verified QUMOND endpoints
had relative L2 norms of 7.79 × 10⁻⁶ in density contrast, 1.48 × 10⁻⁵
in peculiar velocity and 7.45 × 10⁻⁶ in thermal energy density.
The vector rms velocity difference was 0.0118 km/s, with a maximum
component difference of 2.57 km/s. Across all recorded centres the
maximum change in C was 0.00127 for the smaller sphere and 0.000165
for the larger. No position crossed the C = 1 boundary between the
two calculations. These differences describe two numerical realizations
of QUMOND. They do not measure the difference between gravity models or
bound the time-step error.
