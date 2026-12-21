# How the early velocity response changes with time

[Plan](peak_qpp_growth_plan_2026-12-21.md) ·
[Reader](tools/peak_qpp_response.py) ·
[Velocity decomposition](tools/peak_qpp_growth.py)

We study the same 33 parent cells at two epochs in each of two zooms.
The QUMOND parent selected q_PP at (244, 168, 81). The ΛCDM parent
selected l_PP at (210, 232, 191). Each measurement covers 8,650,752
fixed comoving positions. The proper cell width grows from 91.13 to
105.82 pc. All averages use cell volumes. The same realization supplies
both locations, which do not constitute an independent galaxy sample.

In the [three calculations](peak_r2_response_2026-12-21.md), Q and N
start with identical gas and use the same background. Q uses QUMOND
and N uses Newtonian gravity. L includes CDM and has different initial
fields and expansion history. We compare the fields at z = 98.2461 and
84.4710. Q and N reach steps 8 and 160, while L reaches 9 and 63.
Q restarted from step 8. N evolved continuously. The comparison spans
the early evolution of gas with no resolved galactic disc.

## What grows?

For each velocity difference we subtract its mean over the 33 cells.
G = Q − N measures the response to changing the force law on matched
initial gas. D = Q − L − (aᵢ/a)(Qᵢ − Lᵢ) subtracts the initial peculiar
velocity difference propagated under free expansion. D still includes
the different backgrounds, initial density fields and CDM. The last
column gives ⟨G · D⟩ / ⟨D · D⟩. It is a signed projection.

| Site | z | Q − L (km/s) | D (km/s) | G (m/s) | G within parents (m/s) | Projection |
|---|---:|---:|---:|---:|---:|---:|
| q_PP | 98.25 | 8.4574 | 0.11989 | 5.249 | 1.624 | −0.02135 |
| q_PP | 84.47 | 9.3908 | 2.40986 | 114.139 | 35.307 | −0.02348 |
| l_PP | 98.25 | 10.2017 | 0.12941 | 4.788 | 1.481 | −0.01286 |
| l_PP | 84.47 | 11.2201 | 2.60227 | 102.399 | 31.672 | −0.01363 |

The columns of speeds give volume-weighted rms values. The projection
is negative at both sites at both epochs. At the second epoch, replacing
N by Q reduces the rms difference from L after the reference subtraction
from 2.468 to 2.410 km/s at q_PP and from 2.639 to 2.602 km/s at l_PP.

## Where does the response occur?

![Velocity components at two sites](results/peak_growth_plot_1799857/response.png)

[Figure PDF](results/peak_growth_plot_1799857/response.pdf) ·
[Figure values and variance fractions](results/peak_growth_plot_1799857/summary.json)

Bulk motion measures differences among the mean velocities of the 33
parent cells. Within each cell, we fit a linear velocity gradient. Its
trace measures isotropic expansion or contraction. The remaining
symmetric part gives shear and the antisymmetric part measures local
rotation. The residual is what remains after this linear fit. All five
quantities in the figure are speeds, computed for the response G.
The figure uses the native L14 data. The term labelled residual here
differs from the reference-subtracted velocity difference D.

At z = 84.47 the isotropic and shear terms reach 22.43 and 27.26 m/s
at q_PP and 19.56 and 24.91 m/s at l_PP. In each case the cosine
between the early and late patterns exceeds 0.99998 for both terms.
Shear in G points partly against shear in D at q_PP (cosine −0.171)
and partly along it at l_PP (+0.354). Both signs persist after
averaging to L11. A common growth in amplitude therefore does not
imply that the same components drive the contrast with ΛCDM at both
sites.

The rms response grows by factors of 21.74 and 21.39 at q_PP and
l_PP. Within each parent the corresponding factors agree to two
decimal places. Averaging the velocities over cubes of 8³ L14 cells
reduces the full rms response by about 0.074 per cent at both sites
and both epochs. The terms left after subtracting the 33 individual
linear fits have rms amplitudes of only 0.242 and 0.198 m/s at the
later epoch. A small residual in this test may also reflect the
smoothness of the initial fields.

## Does the aperture explain the common fraction?

In all four measurements the differences among parent means account
for 90.43 per cent of the mean square response. This coincidence
motivated a [separate geometric check](peak_growth_affine_plan_2026-12-21.md).
Consider any velocity field of the form v = b + A x with constant
gradient A. In units of the width of a parent, the parent centres
have variance 26/33 along each axis. The 64 child positions along
any axis have variance (1 − 64⁻²)/12 within each parent. Both
covariance matrices are isotropic. The common factor tr(A Aᵀ)
therefore cancels in the fraction of the variance between parents.

The predicted fraction is 90.43689 per cent for **any** nonzero A.
To test the premise directly, [Grammar 1799864](results/peak_growth_affine_1799864/summary.json)
at 66b9357a fitted one velocity gradient to G over all 8,650,752
positions. The [code](tools/peak_growth_affine.py) tests an exact
affine flow and recovers the previous rms and between-parent terms.
The final column below gives the remaining mean square divided by
the original mean square after removing the aperture mean.

| Site | z | Between parents (%) | Rms after one fit (m/s) | Remaining mean square (%) |
|---|---:|---:|---:|---:|
| q_PP | 98.25 | 90.43104 | 0.1441 | 0.07539 |
| q_PP | 84.47 | 90.43143 | 3.0860 | 0.07310 |
| l_PP | 98.25 | 90.43326 | 0.1215 | 0.06436 |
| l_PP | 84.47 | 90.43314 | 2.6341 | 0.06617 |

A single gradient explains more than 99.92 per cent of the mean square
response in every case. Its trace is negative at both epochs at both
sites, indicating more convergent motion in Q relative to N. This
result gives no sign for the absolute divergence in Q alone. The
common fraction of about 90.43 per cent follows from the aperture
geometry to within 0.006 percentage points. It supplies no distinctive
test of QUMOND. The response beyond a single gradient also grows and
its pattern has a cosine above 0.9998 between epochs at both sites.
The next comparison should track that component separately as the
density contrast increases.

## Checks and provenance

Grammar [1799836](results/peak_qpp_growth_1799836/summary.json) used
93d0b717 for q_PP. Grammar [1799847](results/peak_lpp_growth_1799847/summary.json)
used 0c6f0bca for l_PP. Each job read six existing snapshots on one CPU
with a 24 GiB allocation. Neither wrote new snapshots. The scripts verify
checksums, restart links, matching baryon inputs, the Q and N executable,
the gravity switch at initialization and the snapshot times and units.

| Site | Q early, late | N early, late | L early, late |
|---|---|---|---|
| q_PP | 1790529, 1790641 | 1790597, 1790674 | 1790530, 1790654 |
| l_PP | 1782177, 1789254 | 1782256, 1790673 | 1782345, 1782492 |

Each comoving address occurs once per field. Initial L14 averages
match the L11 files within the 10⁻⁴ relative rms tolerance. The q_PP
measurements at the early epoch reproduce the archived values from
1799782. A synthetic velocity field with known power in each component
tests the decomposition. The component powers and signed cross terms
recover the independently computed mean squares and projections both
before and after the parent means are removed.

These fits use fixed volumes and give no orbits or circular speeds.
They cannot establish convergence with respect to AMR boundaries,
time stepping or refinement. A calculation at a later epoch must
measure the response again before relating it to galaxy structure.

[Grammar 1799857](tools/peak_growth_plot.py) at 934eddff drew the
figure and checked the total and internal powers from the five terms.
The geometric check used the original Q and N snapshots. All four
jobs completed on Grammar and produced only compact diagnostics.

## Follow-up near z = 71

Grammar 1799881 at 91965a8e is pending success of QUMOND 1790730.
Newtonian control 1791920 has completed. This [analysis](tools/peak_affine320.py)
uses the original q_PP branch only. It checks the step-160 result again
and fits the same field at step 320. It projects the new residual onto
the old one and measures the part orthogonal to the earlier pattern.
This tests whether the spatial form changes as the amplitude grows.
The job requests one CPU and 12 GiB for up to 30 minutes with no
new snapshots or backups. No step-320 measurement is available yet.
