# Moving the DDO 133 halo boundary

Grammar job 1754941, b1088e1. Job 1754935 failed the optimality check.
Normalizing the response columns restored convergence at unchanged tolerance.

Moving the middle boundary from 120 to 156 arcsec changes the peak location.
At 120 it lies at 145–147 arcsec and at 156 it lies at 140–143 arcsec.
In 27 of 333 fits the maximum sampling noise relative to the gap occurs at
the moving boundary. In 98 fits the peak exceeds one third at level 12.
The four-zone residual spans 52.18–57.77% of the target norm. These are
sensitivity tests on the same galaxy. [Boundary sweep](products/edges.csv)

Allowing 146 shells plus two free moments leaves 31.27–33.75% for contrast
up to 0.30. Raising the cap to unity reduces this to 0.019–0.023%.
The latter fit depends on unconstrained tides. It requires a separate
check of whether positive mass can produce them.

## What is bounded

Let b be the complex m=2 force of QUMOND minus Newtonian baryons,
stacking radial and azimuthal components at 147 radii. The denominator
is ||b||, not the total centripetal force. The halo monopole is fixed by
the mean-force match. Each 1 arcsec shell has the same radial density
as in the [original test](../ddo133_quadrupole_1754656/README.md)
times 1 + sin²θ Re(c exp(2iφ)), with a different complex c in each
shell. The cap on |c| is either 0.30 or 1. The latter permits zero
density along some directions. Two additional complex coefficients
allow arbitrary interior and exterior l=2 potential terms proportional
to −R⁻³ and −R². These terms relax physical mass constraints and can
only lower the optimum.

For shell response M and tide matrix T, any unit w perpendicular to T
gives the lower bound

    min ||b − M c − T t|| ≥ Re(w† b) − cap Σ |(M† w)_j|.

The upper bound comes from direct evaluation at feasible c and fitted t.
The [bounds](products/bounds.csv) divide both sides by ||b||.
The [witness arrays](products/witness.npz) store c (146), t (2), and
w (294) for each view and cap. This argument applies on the discrete radial
grid with the adopted vertical dependence. Higher spherical harmonics,
different monopoles and baryonic uncertainties can change the conclusion.
No measured rotation speeds are used. A force residual alone does not
establish velocity discrimination.

