# Outer RAR differences and spherical halo alternatives in eight FIRE-2 galaxies

We compare the [six Core systems](fire_m11q_kinematics_run_2026-12-21.md)
with the two additional MHD+ systems m11c and m11v that passed the
[aperture screen](fire_mhd_plan_2026-12-21.md). We exclude contaminated
apertures. All results concern snapshot 600 and a fixed 20 kpc source.
FIRE-2 total gravity includes the simulated dark matter. For QUMOND we
solve for the same stars and gas, with no dark halo or imposed external
field. All models here use the mean inward force in the disc plane.
The gas has evolved only in the original simulations.

[Grammar 1797446](results/rar_p2_firehalo_1797446/) tested seven hosts.
[Grammar 1797459](results/rar_p2_firepopulation_1797459/) included
m11c and reproduced every earlier row for the other seven. Each of
the twenty rings at 0.75 to 10.25 kpc requires an effective sample
of at least 100 and positive inward forces. We require less than 5 per cent
change in all three forces when doubling resolution from 256³ to 512³
in a 64 kpc box and separately when widening the box to 96 kpc with
384³ cells at constant spacing. The outer sample comprises 55 eligible
rings beyond 7 kpc. We treat m11c and m11v as separate hosts and check
the six Core galaxies alone because the simulation physics differs.

## What changes at fixed baryonic acceleration?

We use the same reference as the [local RAR comparison](tools/rar_fire_localrar.py).
For each ring, Δ = log₁₀(g / gref) with gref = gbar / [1 − exp(−√(gbar/a₀))]
and a₀ = 1.2 × 10⁻¹⁰ m s⁻². QUMOND uses the simple interpolation
function and a separate elliptic solve. For each galaxy we give equal
weight to eligible radii and then equal weight to galaxies.
Between is the population standard deviation of galaxy means.
Within is the square root of the mean of the eight radial variances.
The three contributions, mean, between and within, add in quadrature
to the uncentred RMS. All entries are in dex.

| Sample | Field | Mean | Between | Within | RMS |
|---|---|---:|---:|---:|---:|
| All radii | FIRE total | −0.0627 | 0.1545 | 0.0696 | 0.1807 |
| All radii | QUMOND | −0.0311 | 0.0196 | 0.0233 | 0.0435 |
| Outer | FIRE total | −0.0366 | 0.1431 | 0.0151 | 0.1485 |
| Outer | QUMOND | −0.0126 | 0.0139 | 0.0060 | 0.0197 |

[Dispersion table](results/rar_p2_firepopulation_1797459/dispersion.csv).
On the six Core hosts alone the outer between-galaxy values are
0.1562 and 0.0146 dex. The hosts span different absolute accelerations,
so we also directly match rings across galaxies.

Nine of the 28 galaxy pairs have at least one pair of outer rings
within 0.03 dex in gbar on every grid. We compare Δ at these 56
ring pairs. Each galaxy pair gets equal weight, shared among all its
matches. These pairs reuse galaxies and radii. They do not form 56
independent measurements. The following RMS values use the fine grid.

| Treatment of the offset of each galaxy | FIRE total | QUMOND |
|---|---:|---:|
| No offset | 0.1200 | 0.0199 |
| Fit on these same outer differences | 0.0162 | 0.0059 |
| Mean Δ from eligible radii ≤ 5.25 kpc | 0.1284 | 0.0221 |
| Mean Δ from eligible radii ≤ 6.25 kpc | 0.1156 | 0.0202 |

The [in-sample fit](results/rar_p2_firepopulation_1797459/matched.csv)
subtracts a constant per galaxy by weighted least squares. The matrix
of pairwise differences has rank six. Even with just the closest gbar
match per galaxy pair, the RMS drops from 0.1222 to 0.0103 dex in FIRE
and from 0.0181 to 0.0017 dex in QUMOND. Only three linear combinations
of those nine differences remain after fitting. This fit can absorb
much of the apparent distinction. The [inner calibration](results/rar_p2_fireanchor_1797482/holdout.csv)
does not predict comparable cancellation. These tests share hosts and
were chosen after the initial analysis.

[Grammar 1797482](results/rar_p2_fireanchor_1797482/regular.csv)
checked the original regularity flags at eight azimuths, 100 pc pixels
and 1 or 2 kpc beams. **No matched outer pair has a regular view of
both galaxies at the same beam size.** This rules out a direct claim
about recoverable gas rotation for this sample. The first analysis
1797474 stopped because its default list omitted m11c. The completed
analysis checks all eight hosts and the full number of fits.

## What can a flexible spherical halo reproduce?

For each target speed V = √(g R) and tolerance e in km/s, the allowed
interval for G Mhalo(<R) runs from R [max(0, V − e)² − Vbar²] to
R [(V + e)² − Vbar²]. A nonnegative spherical density requires
nondecreasing mass starting at zero. A nonincreasing density also
requires mass to be concave in R³. Piecewise linear interpolation
in that coordinate constructs a halo of constant-density shells.
The inner shell fills the sphere out to the first fitted radius.
A density of zero outside the last constraint is allowed.

We form the running maximum of zero and the lower limits, followed by
the least concave majorant. If this curve exceeds any upper limit,
no such halo exists at that tolerance. We bisect in speed and verify
the boundary with an independent linear program in shell densities
at ±0.0001 km/s where applicable. The [solver](tools/rar_p2_firehalo.py)
also tests decreasing, hollow and negative-mass controls. This is an
isolated spherical force model fitted to the tabulated mean fields.
It does not establish a positive phase-space distribution, a cosmological
abundance, or a self-consistent evolved equilibrium.

The [unconstrained fits](results/rar_p2_firepopulation_1797459/bounds.csv)
on the fine mesh reproduce every FIRE total profile. The largest
minimum error for QUMOND is 0.476 km/s over all eligible rings (m11b)
and 0.353 km/s outside 7 kpc (m11v). For the four [original m11b
radii](fire_outer_slope_2026-12-21.md) it is only 0.034 km/s.
For each radius the range calculation uses the interval spanning
all three grids. It can choose different positions within that interval
at different radii. It gives an optimistic lower bound and does not
constitute a simultaneous fit to all meshes.

## Where does knowledge of the enclosed dark mass help?

[Grammar 1797495](results/rar_p2_fireedge_1797495/mass.csv) used
the dark particle positions and masses in the original apertures,
checking the full mass totals against their extraction records.
We constrained the halo mass at one radius outside the fitted interval.
The values below are minimum possible maximum absolute speed errors
in km/s for a nonincreasing spherical density. Each row compares
outer QUMOND circular speeds with the family of Newtonian baryon
plus halo profiles. A mass width w permits M times 10^(±w). The last
column gives the largest error for the original FIRE forces with
an exact mass constraint. It measures how strongly this simplified
spherical prescription conflicts with the native total force.

| Mass radius (kpc) | Median, exact | Maximum, exact | Hosts above 1 km/s, exact | Hosts above 1 km/s, ±0.10 dex | FIRE maximum, exact |
|---|---:|---:|---:|---:|---:|
| 11 | 7.23 | 16.82 | 7 | 3 | 0.557 |
| 12 | 2.58 | 11.75 | 6 | 2 | 0.025 |
| 14 | 0.04 | 5.46 | 3 | 1 | 0 |
| 16 | 0 | 2.78 | 1 | 0 | 0 |
| 18 | 0 | 1.08 | 1 | 0 | 0 |
| 20 | 0 | 0.35 | 0 | 0 | 0 |

![Host-level offsets and the minimum error of a spherical halo fit](results/rar_p2_fireedge_1797495/halos.png)

[PDF](results/rar_p2_fireedge_1797495/halos.pdf).
The upper panel shows outer means with radial standard deviations,
not errors on the mean. The lower panel compares the speed limits on
the fine grid. In the [three-grid range](results/rar_p2_fireedge_1797495/minimum.csv)
the two cases exceeding 1 km/s at 12 kpc with ±0.10 dex still give
5.59 km/s for m11q and 2.62 km/s for m11v. The [omission checks](results/rar_p2_fireedge_1797495/matched_summary.csv)
give raw matched RMS values of 0.0928–0.1381 dex in FIRE and
0.0163–0.0223 dex in QUMOND after excluding each galaxy in turn.

### Why the two largest differences have different origins

[Grammar 1797520](results/rar_p2_firecause_1797520/causes.csv) reran
the 12 kpc test allowing nonnegative densities of any radial shape.
It also removed the last rotation ring in a separate fit. The earlier
attempt 1797515 stopped on a missing import for the unit conversion.

For outer mass M at radius A a nonnegative spherical density requires
M(<r) ≤ M for r < A. If density cannot increase outwards, the mean
interior density cannot increase either, so M(<r) ≥ M (r/A)³.
These inequalities place upper and lower bounds on the dark contribution
to squared speed at any one ring. Fitting the entire curve can be more
restrictive. We obtain the following limits using A = 12 kpc,
a mass interval of ±0.10 dex and the fine mesh.

| Host | Nonincreasing density | Nonnegative only | Nonincreasing, last ring removed |
|---|---:|---:|---:|
| m11q | 5.776 | 0 | 4.245 |
| m11v | 2.645 | 2.645 | 0.353 |

For m11q the uniform-density lower bound alone forces a discrepancy
of at least 4.760 km/s at 10.25 kpc. A halo that can build up density
outwards evades the constraint. For m11v even placing all permitted
mass inside 10.25 kpc gives too little acceleration at that radius.
The last ring drives most of that difference.

For a second check we [optimized the mass at 12 kpc](results/rar_p2_firecause_1797520/limits.csv)
subject to maximum speed errors of 1, 3 and 5 km/s. At 3 km/s
the allowed mass for m11q is 0.369–0.675 times the actual simulated
dark mass. For m11v it is 1.248–2.158 times the simulated value.
These bounds assume a nonincreasing spherical density and the fixed
baryons. The gas regularity check failed in every tested projection
of both hosts.

### Interpretation

A single unrestricted halo per galaxy can hide most of the intrinsic
speed distinction, including the m11b sign change. Knowledge of the
enclosed mass just beyond the fitted interval can have much more
leverage than a constraint at twice the outer radius. Here the particle
inventory belongs to the same simulated galaxy as the total gravity.
It is an internal consistency test, not an independent observable.
A future comparison should specify what independent information
actually constrains the potential, how the mapping depends on gravity,
and how the gas traces the radial force. We cannot use an inferred
Newtonian dark mass as a common measured input to both theories.
