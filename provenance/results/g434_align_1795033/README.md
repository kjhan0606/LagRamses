# Do the two accelerations point in the same direction?

We use the [matched expansion factor](../g434_work_match_1793781/)
and recompute the periodic fields. The primary comparison subtracts
the mean acceleration within each window. This operation removes a
uniform acceleration from the comparison after solving the equations.
It does not remove the external field from the QUMOND equation.

| Symbol | Acceleration |
|---|---|
| L | Newtonian gravity from the ΛCDM gas and CDM |
| Lb | Newtonian gravity from the same gas alone |
| Lq | QUMOND gravity from the same gas alone |
| Q | QUMOND gravity from the gas evolved with QUMOND |
| Qb | Newtonian gravity from the gas evolved with QUMOND |
| N | Newtonian gravity from the gas evolved with Newtonian gravity and no CDM |

Q and N start from the same baryon-only initial conditions. L starts
from the corresponding ΛCDM realization with different transfers.
We use N to isolate the effect of changing the evolution law within
the baryon-only setup. Qb instead holds the final gas map fixed.

We concatenate all three vector components across the 1,625 cells.
The cosine is the normalized dot product of the resulting vectors.
The fractional reduction in squared error when moving from A to B is

G(A,B) = 1 − ‖B − L‖² / ‖A − L‖².

A negative value means that B departs further from L.
The three gains in the [table](summary.csv) use (Lb,Lq), (N,Q)
and (Qb,Q). Only the middle one compares two evolved gas models.
The projection coefficients divide the dot products of Lq − L and
Q − Lq with Q − L by ‖Q − L‖². They sum to one but can have either
sign and depend on the choice of intermediate field.

We compare both mesh sizes on the common 128³ grid. The extra test
removes modes with kL_box/(2π) < 4 after projecting the accelerations
onto that grid. It leaves the nonlinear gravitational solution intact.
The [translations](windows.csv) sample an 8³ lattice. We use the 509
windows with no overlap with the original level-8 mask for descriptive
statistics. These windows share the same realization and can overlap
one another. They sample different levels of refinement.

## Matched comparison at z = 65.58

Grammar 1795033 reproduced the five mean vectors and rms values
of [1793790](../g434_resolve_1793790/fields.json) at both resolutions.
The tests include a periodic plane wave, an identical gas map, a
reversal of the acceleration and recovery of the first Fourier mode
above the cutoff. We checked that each pair of projection
coefficients sums to one across all 4,096 rows.

The table subtracts the mean acceleration in each region. The cutoff
is expressed in units of the fundamental wavenumber. The two cosines
compare Lq and Q with L in the original refinement region. The last
two columns concern the 509 translated regions and use G(N,Q).

| Mesh | Cutoff | cos(Lq,L) | cos(Q,L) | G(Lb,Lq) | G(N,Q) | Median elsewhere | Positive elsewhere |
|---|---:|---:|---:|---:|---:|---:|---:|
| 128³ | 0 | 0.988 | −0.558 | 96.73% | −39.72% | 3.327% | 379 |
| 256³ | 0 | 0.988 | −0.553 | 96.68% | −38.92% | 3.266% | 379 |
| 128³ | 4 | 0.988 | −0.586 | 96.75% | −11.89% | −0.077% | 231 |
| 256³ | 4 | 0.988 | −0.580 | 96.74% | −11.72% | −0.075% | 232 |

On the original ΛCDM gas map the extra QUMOND acceleration (Lq − Lb)
has 96.6% of the rms of the CDM contribution (L − Lb) and a cosine
of 0.983 with it on the finer grid. Even here the rms of Lq − L is
15.9% of the rms of L. A large reduction in *squared* error need
not imply a small error in a predicted rotation speed. Switching
from Lq to Q accounts for 97.1% of the projection onto Q − L.
This attribution uses the chosen intermediate field. It cannot
separate the initial conditions, expansion histories and subsequent
hydrodynamic and gravitational evolution.

In the translated regions the median cosine of Q with L is 0.318.
It is positive in 397 of 509 windows and drops to a median of −0.027
after filtering. With all modes the median G(Lb,Lq) is 80.9% and
every translated window has positive G(Lb,Lq). The negative cosine
in Group 434 therefore does not describe the typical region of this
box. The sign of the small median G(N,Q) changes when we exclude
long waves. This test filters the endpoint, so it cannot infer the
effect of removing those modes from the initial conditions.

The next comparison should use the regions chosen for compression
in both models. Group 434 is useful as a control for the contrasting
initial flows. It cannot establish which model makes a rotating disc
or matches the observed radial acceleration relation.

[Download the figure](../g434_vector_1795051/alignment.pdf)

![Vector agreement versus rms amplitude](../g434_vector_1795051/alignment.png)

The outlined symbols mark Group 434. Faint points mark translated
regions. Blue circles use QUMOND on the ΛCDM gas map. Orange
triangles use the gas evolved in QUMOND. The left panel includes
all modes. Both panels subtract the local vector mean and use
fields from the 256³ calculation.
