# Can a spherical halo reproduce the WALLABY predictions?

[Grammar 1794964](summary.csv) tests the ten candidates in the
[coverage inventory](../rar_p2_ring_inventory_1778409/) and the separate
[NGC 5088 candidate](../rar_p2_s4g_force_1790220/). The inputs are
predicted, intrinsic radial accelerations. We did not open any test
velocities. Each match uses a different halo. A fit does not show
that galaxy formation produces such a halo.

## Result for the same baryonic profile in both models

For each configuration, minimize the largest fractional speed error
relative to QUMOND across the inward rings. The quoted ranges span
model variants. They have no associated confidence level.

| Candidate | Inward rings | Exact matches with nonincreasing density | Minimum speed error |
|---|---:|---:|---:|
| Six DR1 imaging pilots with flag 0 | 3–4 | 48/48 | 0 |
| J100342−270137 (flag 4) | 6 | 0/8 | 0.72–3.00% |
| J100426−282638 (flag 4) | 5 | 8/8 | 0 |
| J125956−192430 | 3 | 0/8 | 9.51–13.99% |
| J130235−113803 | 6 | 4/8 | 0–2.55% |
| J132019−123420 (NGC 5088 candidate, on hold) | 10 | 18/18 | 0 |

In 78 of 98 cases a halo with nonincreasing density can reproduce
all sampled circular speeds exactly. All 98 admit a nonnegative
spherical density if it can increase outwards. These are configurations
of 11 candidates and share the input images. In particular the earlier
QUMOND–NFW difference near 30 arcsec in the NGC 5088 candidate can
vanish for other spherical profiles. Sampling and the candidate's H I
asymmetry remain separate issues.

The J125956 result comes mainly from the fourth and fifth rings.
The implied mean enclosed halo density, proportional to
(g_Q − g_bar)/R, increases between them. Restricting the fit to these
two radii gives 9.42–13.99%. Allowing different stellar priors at
fixed numerical setup reduces the minimum to 8.99% for this pair.
At the first two rings QUMOND points outwards. We preserve their
[signed accelerations](signed.csv) and omit them from circular speeds.
J100342 has a smaller discrepancy involving three different radii
and its data quality flag requires investigation.

## Calculation

We use the angular radius r in beam units. A common distance factor
cancels in the relative speed and in the halo constraints. For a
trial fractional tolerance e the allowed halo mass interval, in
scaled units, is

    L = max(0, r² [g_Q max(0,1−e)² − g_bar])
    U = r² [g_Q (1+e)² − g_bar].

We anchor the mass at zero at the origin. Nonnegative density requires
nondecreasing mass. A nonincreasing density also requires concavity
of mass versus r³. We test every ordered pair and every lower-bound
chord against the intervening upper limits. Bisection gives the
smallest feasible tolerance. The least concave majorant of the lower
limits, flattened after its maximum, supplies an explicit profile.
An independent linear program uses nonnegative sphere or shell
weights to check feasibility above and, when possible, infeasibility
below each optimum by 10⁻⁶. Controls include a uniform sphere, a
constant enclosed mass, a rising density and a decreasing mass.

The [784 fits](limits.csv) cross the stellar priors within each setup,
include both halo classes and repeat the calculation after omitting
the first inward ring. Each active constraint lists the original
ring numbers. [Matching profiles](shells.csv) use r² times acceleration
in units of 10⁻¹⁰ m s⁻² for mass and divide its increment by the
corresponding increment in r³ for density. They specify one solution
at the sampled radii. Neither interpolation between the radii nor
the emission weighting of observed velocities is constrained here.

These predictions do not account for gas pressure, streaming, the
velocity response of the beam, inclination errors or the full range
of mass distributions. The comparison is exploratory. A disagreement
with this halo family would not exclude more general distributions
or ΛCDM.
