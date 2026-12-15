# Opt-in stellar velocity covariance at the black hole site cut

The CPU routine kjhan_quenching at 90de543 accepts RAR_SINK_SITE_LEDGER=1
for short tests. It emits one RAR_SINK_SITE_V1 record for each grid that
passes the stellar density threshold, including velocity rejections.
Keep the switch off for large runs until the number of rows is known.
The identifier comprises coarse step, MPI rank, level and grid. Repeated
calls and grid reuse can give repeated identifiers. Rows count evaluations.
They do not count distinct black holes.

The next fields are stellar count, pass bit, scale factor, stellar density
in hydrogen-equivalent units, three original component dispersions in km/s
and six centred covariance elements xx yy zz xy xz yz in (km/s)².
The centred second pass uses the original stellar mean. It leaves all
original selection flags intact. The nearby velocity comment now agrees
with the compiled 20 km/s cut.

Pipe the log to [g434_site_report.py](../../tools/g434_site_report.py).
At fixed membership the largest possible component variance is the largest
eigenvalue. The smallest possible maximum is the mean eigenvalue. To see
this, choose a unit vector with variance equal to that mean, then rotate
the remaining two axes by 45 degrees from the eigenvectors of the projected
two-dimensional matrix. Both remaining diagonal entries equal the mean.
The report counts strict transitions across 400, separates near-boundary
cases, and flags disagreements with the centred calculation.

Grammar 1755011 replayed the earlier 800000-direction summary exactly
with logging disabled. The single-grid Fortran fixture compiled with
OpenMP and two requested threads. Removing ledger lines recovered the
same nine selection and gas debit rows with logging on and off. One
low-density grid produced no record. In the tilted case opposite
velocities ±(7,v,−11) gave the expected outer product, including negative
off-diagonal entries. All eight density-selected grids were susceptible
to orientation, with two failing and six passing the velocity cut. The
stellar test precedes later gas, tracer and exclusion cuts.

Check results.sha256 locally. The input manifest refers to the staged
source. Grammar 1755026 was submitted separately for the full Pop III
adaptive CPU build at the same revision. This fixture does not establish
MPI operation, full-solver execution or site frequencies in a zoom.
