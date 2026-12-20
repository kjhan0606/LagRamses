# Gas contraction at density maxima near redshift nine

## Selection and interpretation

We set the following exploratory criteria after examining the original
pilot positions and the maximum density in QUMOND. We have not selected
the sites on the basis of their velocities. This exercise cannot provide
an independent test of the RAR. It asks whether the two existing centres
miss regions with coherent, three-dimensional contraction at the coarse
resolution of the parent. Keep both original zooms and the six pilot
measurements separate from this search.

Average the gas density inside a sphere of radius two cells (33 cells).
Identify all local maxima of this mean above the global mean in a
periodic 9 × 9 × 9 window. Give the earlier lexicographic index precedence
for exact ties. This choice prevents the inner samples from sharing
cells. The outer spheres can overlap. The single densest cell is a
separate diagnostic. Use the same rule in each calculation. Evaluate
each list at the exact same comoving coordinates in both models and at
both time steps. A correspondence in position need not mean that the
same material occupies the two apertures.

Measure [C](peak_gas_expansion_2026-12-21.md) inside two and four
cells (0.78125 and 1.5625 comoving Mpc/h). A value above one means
that the instantaneous rms radius of the selected gas is decreasing.
Check the formula against a sum over pairs. The more restrictive
criteria use the following tests at the same scale factor in every calculation.

1. Require the smaller sphere to be overdense and denser than the
   larger one. The second condition is equivalent to exceeding the
   mean density of the disjoint shell.
2. Require C > 1 in both spheres. At each radius repeat the calculation
   after removing the most massive cell and separately after shifting
   the centre by one cell in each of six directions. The stable sample
   must satisfy C > 1 in all of these measurements.
3. At each original centre fit peculiar velocity as a linear function of
   physical position with a free intercept and cell masses as weights.
   Add the Hubble flow. Divide the symmetric part of the resulting
   velocity gradient by H(a). Require all three eigenvalues to be
   negative at both radii. This is a test of a fitted flow on these
   scales. It cannot establish virial equilibrium or galaxy formation.

The [analysis](tools/peak_z9_peaks.py) stores zero-based Cartesian cell
indices and tables with axes (radius, position, measurement). Each row
contains the mean density divided by the cosmic mean, C, the three
ordered principal rates in units of H, C without the most massive cell,
the smallest C across six displacements and the largest fraction
of the mass in a single cell. The catalogue order follows decreasing
inner density. The additional selections are exploratory and do not
replace the fixed centres.

## What the parent resolves

[Grammar 1797720](results/peak_z9_peaks_1797720/summary.json) analysed the
QUMOND gas at z = 8.997. The parent spans 100 comoving Mpc/h and has
256 cells per side. Each cell is about 58 physical kpc across. The two
apertures probe the flow on scales much larger than a galactic disc.

The density selection found 56 maxima. At 47 of them the gas contracted
within two cells. At 44 it contracted at both radii. Of these, 43 passed
the displacement and deletion tests on C. Only four also had negative
principal rates along all three axes at both original apertures.
The largest mean density within two cells occurred at (6, 110, 159).
The densest individual cell was at (14, 226, 89). Neither of the two
[original pilot regions](peak_gas_expansion_2026-12-21.md) had C > 1.

## Can the existing zoom cover the gas?

We used the [q_PP initial conditions](results/peak_qpp_fields_1790387/summary.json)
to define two reference volumes. The mask marks 30,114,000 cells at
level 14. The entire stored cube contains 408³ cells, including the
buffer. Divide each count by 64³ to express these volumes in units
of one level 8 cell.

For each aperture we sum the final gas density in units of the mean
over the parent. This gives the gas mass M in units of the mean mass
of a parent cell. In this periodic calculation the gas conserves mass.
The initial field has a maximum density D in units of its own mean.
Any region supplying all the gas must therefore occupy at least M/D
parent cell volumes. A region of volume V can supply at most DV/M of
the mass, capped at unity. The argument uses only the resolved initial
field and allows the patch to lie anywhere. Refinement can add new
modes and change the flow. The estimate does not locate the initial
material or prescribe the resolution needed for a smaller galaxy.

[Grammar 1797755](results/peak_z9_supply_1797755/summary.json) measured
D = 1.002703 at z = 99. The mask and the full cube could initially
supply at most 115.19 and 259.78 mean cell masses. For the smaller
aperture, seven of the 56 maxima passed the mass condition for the
mask. Only one of the 43 sites with stable C passed. None of the four
sites with three negative principal rates passed even for the full
cube. For the larger aperture the whole cube was too small for every
site.

| Rank by inner density | Centre | Minimum inner source volume in parent cells | Maximum fraction from the mask | Maximum fraction from the cube | Three negative rates in every test |
|---|---|---:|---:|---:|---|
| 1 | (6, 110, 159) | 3408 | 3.37% | 7.60% | No |
| 2 | (15, 226, 88) | 3149 | 3.65% | 8.23% | Yes |
| 3 | (5, 101, 158) | 2982 | 3.85% | 8.69% | No |
| 4 | (251, 230, 115) | 2911 | 3.95% | 8.90% | Yes |

The last column checks six shifts, excision of the most massive cell
and a fit with equal cell weights, separately at both radii. At rank 1
the largest outer rate changed from −0.064 H to +0.100 H for one
of the shifts. At rank 3 removing the most massive cell changed
the sign at both radii. At ranks 2 and 4 all the rates stayed negative.
The test was exploratory. The initial mass constraint rules out simply
moving the same mask to cover either entire inner aperture. Future
zooms need to trace which gas supplies the smaller object of interest.

## Kinematic comparison

Use all 56 QUMOND positions and the six pilots in each run. Keep the
original QUMOND ranks fixed. A sample selected on QUMOND density can
favour that model. The independent peak lists in jobs 1797725 and
1797726 allow the selection to be checked in both directions.

For [each aperture](tools/peak_z9_spin.py) subtract the position and
peculiar velocity of the centre of mass and add the local Hubble flow.
Project these physical velocities onto the radial direction and the
azimuthal direction around the net angular momentum. Divide the kinetic
energy of each component by the total kinetic energy in the same
frame. Thermal energy is excluded. The inward fraction includes only
negative radial velocities. The corotating fraction includes only
positive azimuthal velocities. The rotation axis is fitted separately
at each radius. We also report the contribution of a rigid rotation
with the same projected angular momentum and moment of inertia.
The reported ranges include the original measurement, the six shifts
and the deletion test. These fractions describe resolved gas motion.
They do not measure the force balance of a rotationally supported disc.

### Rotation and radial motion near z = 9

[Grammar 1797776](results/peak_z9_spin_1797776/summary.json) checked
pure expansion, contraction, rigid rotation about either orientation
and a mixture of counterrotating streams. It recovered C and the largest
principal rate at both radii for all 56 peaks. The mass conversion uses
the length and density units written by the simulation.

The table gives fractions of kinetic energy in the original apertures.
The inward and azimuthal components are orthogonal. The latter includes
both directions of rotation. Co-rotation counts only gas moving in
the same sense as the net angular momentum. The two apertures overlap.

| Rank | Radius in cells | Gas mass (10¹² M☉) | Inward | Azimuthal | Co-rotation |
|---|---:|---:|---:|---:|---:|
| 1 | 2 | 4.12 | 0.655 | 0.156 | 0.083 |
| 1 | 4 | 9.01 | 0.521 | 0.224 | 0.112 |
| 2 | 2 | 3.81 | 0.678 | 0.220 | 0.137 |
| 2 | 4 | 8.51 | 0.593 | 0.233 | 0.128 |
| 3 | 2 | 3.60 | 0.493 | 0.177 | 0.117 |
| 3 | 4 | 8.06 | 0.497 | 0.284 | 0.161 |
| 4 | 2 | 3.52 | 0.542 | 0.313 | 0.223 |
| 4 | 4 | 8.52 | 0.552 | 0.248 | 0.125 |

At ranks 2 and 4 the inward fraction exceeds one half for both radii
and all centre shifts and deletions. Across those tests the smallest
inward fraction was 0.536 and the largest azimuthal fraction was
0.313. The axis changes with aperture. The inner and outer unit
angular momenta have dot products of 0.720 and 0.658. At q_PP the
inner sphere has 7.56 × 10¹⁰ M☉ of gas. Only 0.017 of its kinetic
energy is in inward radial motion, despite substantial radial motion
in total (0.584).

The two robust peaks trace infall at physical radii of approximately
116 and 232 kpc. A smaller rotating object could still form inside
either region. Keep the original pilots as controls. Before changing
the zoom footprint, compare the same comoving apertures at half the
time step and in ΛCDM. For any proposed smaller target, measure the
origin of its gas using tracers and test force convergence at the
intended rotation curve radii.

Grammar 1797790 depends on 1797725 for ΛCDM. Grammar 1797791 depends
on 1797726 for the shorter QUMOND step. Both use the analysis from
63fd5b5c and require the original QUMOND catalogue and the archived
gas flow measurements to agree. Neither job evolves the system or
writes another snapshot.

## Gravity at fixed comoving positions

[The analysis](tools/peak_z9_gravity.py) uses the mass-weighted
moment of the peculiar gravitational acceleration. For each gas cell,
let **r** denote its proper displacement from the centre of mass.
Let **g** be its acceleration after subtracting the mean acceleration
of the gas. We report

A = −⟨**r** · **g**⟩ / √⟨|**r**|²⟩.

The brackets denote mass averages over the aperture. A uniform external
acceleration cancels. A tidal gradient can contribute. Positive A
indicates inward gravitational forcing in this projection. The moment
does not include background acceleration, pressure forces or fluxes
through the aperture. A need not equal the acceleration inferred
from a circular orbit. No rotation speed or disc RAR follows from
this measurement.

For each evolved density field, solve the periodic Poisson equation
for the gas contrast. Use the Newtonian potential to evaluate the
QUMOND source at cell faces and solve a second Poisson equation.
We use a₀ = 1.2 × 10⁻¹⁰ m s⁻² and the same conversion to physical
units as the simulation. We check the global rms of the reconstructed
QUMOND acceleration against the final solver log. Agreement in this
norm alone cannot validate individual cells or refined boundaries.

In ΛCDM deposit the dark matter particles by cloud in cell and solve
for their gravity together with that of the gas. Reconstruct the
potential at the density epoch because the dump precedes the last
force evaluation. Check the native fourth-order gradient against
the gravitational energy in the log. The comparison uses the same
two-point centred gradient for every model. For the gas evolved in
ΛCDM the second QUMOND solve is a diagnostic with the gas distribution
held fixed. It isolates how the prescription for gravity changes A
for the same gas. Each native calculation uses its own evolved gas,
mass weights and background.

### Matched test at z ≃ 49

[Grammar 1797823](results/peak_z9_gravity_1797823/summary.json) checked
both calculations at a = 0.0200071573. The fractional difference in
the QUMOND rms was −4.4 × 10⁻¹⁵. The reconstructed ΛCDM energy was
−1.700063 × 10⁻⁸ in code units. The executable printed −1.70 × 10⁻⁸.
The difference lies within its rounding interval.

The table gives A inside two cells in units of 10⁻¹² m s⁻². Each
column specifies which gravity law and which gas distribution enter
the measurement. The last column includes the evolved dark matter.

| Position | QUMOND on QUMOND gas | QUMOND on ΛCDM gas | ΛCDM on ΛCDM gas |
|---|---:|---:|---:|
| Rank 2 | 3.692 | 3.491 | 3.468 |
| Rank 4 | 3.839 | 1.145 | 1.598 |
| l_PP | 0.255 | 6.233 | 8.832 |
| q_PP | 0.408 | 2.131 | 5.312 |

For rank 4 the ΛCDM value crosses zero under the centre and deletion
tests. The native models give different orderings at the original
pilots and the later QUMOND peaks. Selection at z ≃ 9 therefore
conditions this earlier comparison. These positions neither sample
the volume fairly nor track a fixed collection of particles.

### QUMOND at z ≃ 9

[Grammar 1797822](results/peak_z9_gravity_1797822/summary.json) found
a fractional rms difference of −6.0 × 10⁻¹⁵. The table gives A for the
same gas in units of 10⁻¹¹ m s⁻². The last column divides the two
projections. The two apertures overlap.

| Rank | Radius in cells | Newtonian gas | QUMOND | Ratio |
|---|---:|---:|---:|---:|
| 2 | 2 | 2.943 | 5.389 | 1.831 |
| 2 | 4 | 2.147 | 4.480 | 2.087 |
| 4 | 2 | 2.071 | 4.307 | 2.080 |
| 4 | 4 | 1.808 | 4.028 | 2.228 |

The ratio increases with aperture in both regions even though the
absolute inward projection decreases. The two ranges from the
displacements and mass deletion do not overlap at either site.
For rank 2 they are 1.830–1.957 and 2.087–2.131. For rank 4 they
are 2.077–2.137 and 2.218–2.252. These ranges describe sensitivity
to the centre and weights. They have no statistical confidence level.

We also test whether one scalar can reproduce all the internal
acceleration vectors. Subtract the mass-weighted mean separately
from each field. For these centred Newtonian and QUMOND vectors
**x** and **y**, the least-squares coefficient is
α = ⟨**x** · **y**⟩ / ⟨|**x**|²⟩. We report the rms of
**y** − α**x** divided by the rms of **y**. We then allow a different
signed coefficient for each cell. The remaining transverse component
sets a lower bound on the error for any rescaling of these centred
vectors. The test applies to the order of operations specified here.
It does not constrain a nonlinear transformation applied before
subtracting the mean or a prediction for one projected velocity.

[Grammar 1797836](results/peak_z9_gravity_1797836/summary.json) also
compared all three components of the reconstructed QUMOND field
with the accelerations in the snapshot, using the Cartesian address
of each of 256³ cells. The relative L2 error was 1.31 × 10⁻¹⁴.
The largest absolute component difference divided by the global
rms field was 9.02 × 10⁻¹⁴. This checks the implementation of the
same discrete equations on a uniform mesh. It leaves the spatial
discretization error and AMR interfaces untested.

| Rank | Radius in cells | α | Relative rms error for one scale | Transverse fraction |
|---|---:|---:|---:|---:|
| 2 | 2 | 1.849 | 6.15% | 2.78% |
| 2 | 4 | 1.973 | 11.12% | 2.73% |
| 4 | 2 | 2.055 | 4.58% | 2.88% |
| 4 | 4 | 2.126 | 7.91% | 3.15% |

The fitted coefficient describes the whole vector field and differs
from the ratio of inward projections. In both regions one common
coefficient works less well in the larger aperture. Even independent
scales leave a transverse component. Its magnitude could depend on
resolution and the anisotropy of the discrete gradient. These results
concern infall around two QUMOND peaks. They give no direct estimate
of a difference in observed rotation curves.

Grammar 1797850 depends on 1797725 and compares both models at the
same scale factor near z = 9. Grammar 1797851 depends on 1797726 and
repeats the QUMOND measurement with half the integration step. Both
use revision bcf9dcd0. The original pilot positions remain controls.
