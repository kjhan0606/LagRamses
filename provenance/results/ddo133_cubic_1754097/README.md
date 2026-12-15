# Third-order response in DDO 133

Grammar job 1754097 used [revision 20a1d56](https://github.com/kjhan0606/LagRamses/tree/20a1d564ecceac05d6385f7fb0f1c1fbeddccdfa).
The [phase test](../ddo133_phase_1754077/README.md) defines the
pressure, background flow and damped response operator. Each model
uses the same assumptions at every perturbative order. Pressure
perturbations and changes in the mass distribution remain excluded.

## Test

Write the velocity response to an imposed asymmetric force scaled
by ε as ε v1 + ε² v2 + ε³ v3. Let A denote quadratic advection.
The forcing for v2 is −A(v1). The forcing for v3 is

    −[A(v1 + v2) − A(v1 − v2)] / 2.

The second-order solve retains all even modes through eight, including
the azimuthal mean with unit Fourier normalization. The third-order
solve retains all even modes through twelve. The code reconstructs both
forcing fields, checks the ε scaling at half amplitude for the QUMOND
six-ring pressure fit and checks the projected first and second terms
against all 756 entries from the previous run.

At each order, subtract the spherical DC14 prediction from the QUMOND
prediction for the complex line-of-sight third harmonic. The
[table](products/separation.csv) reports the Euclidean norms in km/s
of these differences and their partial sums. The ratio compares the
third-order term to the second-order term. The 36 comparisons at
each spacing combine three meshes, two pressure fits and six halo
assignments for one galaxy. The shorter radial selections drop one
or two rings at each end after differentiation. All spacings use the
same underlying force maps. No measured velocity enters the test.

## Results

The [summary](products/summary.csv) shows that the third term equals
or exceeds the second in 34, 18 and 36 of 36 six-ring comparisons at
11, 5.5 and 1 arcsec spacing, respectively. The corresponding median
ratios are 1.10, 1.02 and 1.27. For the central pair at 132 and
143 arcsec the ratios exceed unity in every comparison and range
from 1.30 to 2.00. Removing endpoints therefore leaves substantial
sensitivity to higher orders.

For example, the fine mesh with index 45 and the six-ring pressure fit
gives a linear difference norm of 3.72–3.73 km/s and a second-order
partial sum of 3.49–3.52 km/s across spacings. The third-order partial
sum ranges from 2.66 to 4.07 km/s. Repeated radial differentiation
can amplify interpolation errors, especially below the mesh scale.

The series shows no reliable order hierarchy for this contrast at
full forcing. These three terms cannot establish mathematical
divergence or distinguish numerical error from a physical breakdown
of the assumed flow. Keep these templates exploratory. A direct
nonlinear gas response with independent spatial refinement and
controlled boundaries is needed before using the contrast to select
a gravity model.
