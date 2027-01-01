# How much gas could have rapid azimuthal motion despite a small mean velocity?

Gas moving in opposite directions can give a small mean azimuthal
velocity. The existing [G451 ring measurements](../../tools/g451_centre_rings.py)
also give its variance. We can use this extra information to constrain
the combined weight of both senses of rotation, even though the archive
does not contain a joint distribution of radial and azimuthal velocities.

## Bound on the sampled weight

Each ring has 64 azimuths with weights proportional to the gas density.
Several samples can lie in the same AMR cell. All averages below use
these normalized weights. The velocities refer to the gas plane and the
bulk motion within two proper kpc. Write X for the outward proper velocity
and Y for the signed azimuthal velocity. The expansion speed H(a)R adds
to the mean of X and leaves its variance unchanged.

Let A denote the event \(X\leq |Y|\) and p its weight. A includes
all samples that have \(|Y|\geq |X|\), regardless of the sign of Y,
as well as all inward motions. For
\(\mu=E[X]\), \(s^2=\mathrm{Var}(X)\) and \(t^2=E[Y^2]\),
Cauchy–Schwarz gives
\[
  \mu p-s\sqrt{p(1-p)}\leq E[X\,1_A]
  \leq E[|Y|\,1_A]\leq t\sqrt{p}.
\]
The first inequality uses the covariance between X and the indicator
of A. For \(\mu>t\), solving for \(\sqrt{p}\) gives
\[
  p\leq\left(\frac{\mu t+s\sqrt{\mu^2+s^2-t^2}}
                        {\mu^2+s^2}\right)^2 .
\]
If \(\mu\leq t\), we report the trivial upper bound of one. Setting
t to zero gives the separate bound on nonpositive radial velocities.
The calculation assumes no distribution for either velocity and does
not require independent samples. A small upper bound rules out a large
hidden population in that sampled ring. A large upper bound is
inconclusive. The weight is local to the ring and does not measure
a fraction of the total gas mass.

## Relation to the acceleration comparison

For inward median relative gravity g, the [analysis](../../tools/g451_flow_fraction.py)
reports both \(E[Y]^2/(Rg)\) and \(E[Y^2]/(Rg)\). The latter includes
azimuthal dispersion. The difference therefore quantifies how much the
signed mean omits. The denominator includes the homogeneous contribution
\(-(\ddot a/a)R\) using the [archived background parameters](../g451_first_common_expansion_20270101/archived_l12_headers.json).
We verify H(a)R against each stored ring. For nonpositive g both ratios
are undefined. The median force is a reference value across azimuths.
Neither ratio measures the full radial momentum balance or establishes
circular orbits. Only spatially resolved rings contribute to the
summary. Overlapping centres and epochs do not supply independent galaxies.

## Verification and job status

The [five tests](tests.log) include a ring with exactly cancelling
azimuthal velocities that attains the upper bound and 250 synthetic
rings with correlated motions. We tested a missing ring, a changed
Hubble speed and a reversal of the sign of the relative force.
These tests use no measured galaxy velocities.

Grammar [accepted job 1920649](submission.txt) with one CPU, 1 GiB
of memory and a three-minute limit. It waits for the verified table
from job 1917901. Its inputs cover four common epochs and one additional
QUMOND output at redshift 39, with a total of 162 ring measurements
before spatial selection. Only the compact records are required. The
[script](../../tools/g451_flow_fraction.sbatch) matches the spooled
copy from revision e18a08ec284d0edc6d41875c696f76ea613b0e53. The earlier
ID 1920648 in the registration log belongs to the scheduler test.

At registration the analysis had no output. Check the completion
marker and both checksum lists in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_flow_fraction_1920649` before
using `bounds.csv` or `summary.json`. The summary gives the maximum
bound per epoch and model over all resolved centres and separately
over the centre of peak tagged density. These archived calculations
use the earlier L12 initial conditions. The new L13 measurements
will require their own profiles.
