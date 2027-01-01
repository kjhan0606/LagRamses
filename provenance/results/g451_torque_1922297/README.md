# Does gravitational torque predict the growth of angular momentum in G451?

The [velocity fits](../g451_shear_1898087/) show a rise in specific
angular momentum in both zooms. Shear accounts for most of the signal
across the tagged region. To test the origin of the change, we compare
the measured **vector difference** with the integral of the gravitational
torque about the moving mass centroid. The tracer includes the initial
high-resolution region and the buffer. The sample contains no stars
or sinks. Angular momentum of this region cannot identify a disc.

## Measurement

The [input list](snapshots.txt) covers both models at redshifts
84.47, 71.08, 58.83 and 48.98. Each leaf carries a weight equal to the
tagged mass. With proper displacement from the centroid $\mathbf r$,
peculiar velocity relative to the bulk motion $\mathbf u$ and
peculiar gravitational acceleration $\mathbf g$, we measure

$$
\mathbf j=\langle\mathbf r\times\mathbf u\rangle,\qquad
\Delta\mathbf j_g=\int_{\ln a_1}^{\ln a_2}
\frac{\langle\mathbf r\times(\mathbf g-\langle\mathbf g\rangle)\rangle}
{H(a)}\,d\ln a .
$$

The Hubble velocity is parallel to the displacement and adds no angular
momentum. In the simulation units the product of the proper box length
and the peculiar velocity unit is constant. We divide the torque in
code units by $a^2H/H_0$ and multiply by this product to obtain the
integrand in proper kpc km/s. We use the nominal box length throughout,
as in the [velocity analysis](../g451_tracer_flow_1891897/).

The [measurement](../../tools/g451_torque.py) reuses the periodic
[force reconstruction](../g451_paired_force_1892697/) on two meshes
with 128 and 256 cells per side. The calculation preserves the first
moment of the tracer within each force cell. In ΛCDM we compare the
contributions of the gas and cold dark matter with the total. In
QUMOND we solve for the Newtonian and QUMOND fields of the same gas
and take the difference. We also measure the torque from the saved
QUMOND accelerations on the adaptive mesh. The two cosmologies have
different initial perturbations, matter content and expansion rates.

We use trapezoidal integration in $\ln a$ for each interval and the
entire sequence. The signed projection $\Delta\mathbf j_g\cdot\Delta
\mathbf j/|\Delta\mathbf j|^2$ measures the component along the observed
change. The relative vector residual also tests the perpendicular
component. We compare the full interval with Simpson quadrature to
assess sensitivity to sampling. Pressure forces, tracer transport,
spatial resolution and sparse time sampling can all enter a residual.

## Registration and checks

Grammar [job 1922297](submission.psv) uses [revision 2f2590138](https://github.com/kjhan0606/LagRamses/tree/2f2590138c97c38a7422b3fb661b8612ed214c52).
The [stored script digest](registered.sha256) matches the submitted
script. The job reads eight existing files and writes compact records.
The registration does not establish a physical result. Require a
successful Slurm exit, the G451_TORQUE_VERIFIED marker and valid input,
source and output manifests before using torque.json.

The [tests](tests.txt) cover centring, sign, source additivity and
time integration. The [independent fixture](fixture.py) supplies two
unequal-density leaves with equal tracer masses. The fixture checks
noncontiguous indexing, a uniform acceleration offset and the units
of the recovered spin and torque. Run with the pinned tools directory
on PYTHONPATH. The [staging record](replay.txt) gives the check and
digests for the compact inputs.
