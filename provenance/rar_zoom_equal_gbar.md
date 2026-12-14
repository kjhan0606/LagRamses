# Comparing two bends at similar baryonic acceleration

Run `provenance/tools/rar_zoom_equal_gbar.py CUTOUT.json PAIRS.json --tolerance-dex T`
on the output of `rar_zoom_cutout_compare.py`. This reads the existing force
tables. Specify T and the physical ring grid before inspecting the rotation
curve. No matching tolerance is assumed. Use the pilot galaxies to assess
the achievable tolerance and the sampling scale before any held-out test.

At each stride (1, 2 or 4 ring intervals), form all ordered inner and outer
triplets with disjoint radial spans. Require the two central log10 Newtonian
baryon accelerations to differ by at most T dex separately in all three
reconstructions (base, wider box, finer cells). Keep matches with
nonpositive flank or total acceleration in the inventory as unsupported.
The model force gaps never enter the matching rule.

For each triplet, subtract the line through the two flanks in log radius
and log acceleration from the middle value. Positive values indicate an
upward bend. With circular speeds this is twice the corresponding
log-speed bend because the linear log-radius term cancels. Report each
bend and its outer-minus-inner difference for baryons, empirical RAR,
QUMOND, reconstructed baryons plus CDM, and the stored native force.
Subtract each CDM control's difference from the QUMOND difference.
The signed gap is stable in this test only if all six comparisons agree
in sign. The minimum absolute gap is a sensitivity diagnostic in dex.

Inspect both radial spans. Equal strides need not give equal widths in
kpc. Native support is certified only for disjoint leaves within each
triplet, no central leaf hits, and a radial separation larger than a
possible shared leaf diagonal. A failed geometric bound leaves overlap
unresolved. This check does not establish FFT resolution, independent
errors, force convergence or a detection. Rows can reuse the same rings.
The stored force can also differ in epoch from the reconstructed field.
All comparisons here condition on one source snapshot. The observable
gas motion and independent cosmological predictions require separate tests.

## SPARC pilot feasibility

The [pilot runner](tools/rar_pilot_equal_gbar.sbatch) takes one full Git
revision. It reads only columns 0, 3, 4 and 5 of the three specified SPARC
mass models in the pinned archive. It reports the smallest central
acceleration mismatch achievable within each galaxy and the minimum
common tolerance that permits at least one pair per galaxy. If a pilot
has no admissible pair, the latter result is null. These are feasibility
limits. They do not determine the largest physically acceptable mismatch.

Use the existing baryonic screen's radial cuts (inner radius at least
1 kpc, spans 0.5 to 4 kpc, equivalent baryonic speed at least 10 km/s).
Keep all disjoint same-stride pairs regardless of bend amplitude or sign.
The nominal and robust comparisons use the same eligible windows.
The nominal offset uses disc M/L 0.5. The robust offset is the largest
absolute log ratio over a shared disc M/L from 0.3 to 0.7 at fixed bulge
M/L 0.7. Each centre's Newtonian acceleration is a positive affine
function of the common M/L on this interval. The derivative of their
ratio has constant sign or vanishes, so its extreme values occur at the
endpoints. Radially varying M/L is outside this calculation.

At each diagnostic tolerance (0, 0.01, 0.02, 0.03, 0.05 and 0.10 dex),
the output includes the total pair count and the maximum count whose
complete radial spans can be packed without touching. This conservative
geometric count does not account for the beam or common uncertainties.
The archived SPARC decomposition and the numerical zoom cutouts use
different source estimates. A catalogue match must be checked again on
the reconstructed fields before it can be used in the model comparison.

## Covariance and smooth trends

Run `provenance/tools/rar_zoom_pair_power.py CUTOUT.json NOISE.json OUT.json --tolerance-dex T`.
Supply the full list of `radii_kpc` in cutout order and a positive definite
`log10_acceleration_covariance_dex2` matrix in the noise JSON. A covariance
of velocities in km/s would have the wrong units. The forecast uses
midplane forces and externally supplied errors. Beam effects and gas
motions need to enter the observational predictions separately.

Keep all measured pairs with certified native support, including those
whose model ordering changes. The matrix W takes the outer bend minus
the inner bend of each pair. If the ring covariance is L Lᵀ, retain the
right singular vectors of W L with nonzero singular values. Multiplying
these rows by the inverse of L gives uncorrelated unit-variance coordinates
for second moments (statistical independence additionally requires Gaussian
noise). Ring weights in the output follow `used_radii_kpc`. Each row of
the distance matrix represents a QUMOND reconstruction. Columns represent
the three reconstructed halo fields and the stored native field.
The linear statistic maximizes the minimum signed separation over all
12 combinations at noise standard deviation at most one. A zero weight
vector indicates that the calculation found no positive common margin.
A positive distance for every fixed pair need not give a common margin.

The rank is important even when every input pair is local. If the rank
equals the number of used rings minus two, linear combinations recover
all shape information apart from a normalization and a log-radius slope.
Such a joint score cannot isolate local physics. The second calculation
removes a free quadratic in log radius across the used rings. This
sensitivity check can absorb real features and leaves higher smooth
orders unconstrained. In particular, the contrast of x² at a triplet
with log radii a, b, c is −(b−a)(c−b). Its paired difference need not
vanish at equal index stride.

The [synthetic test](../../tests/test_zoom_pair_power.py) uses 13 rings
with equal baryonic acceleration. Its 46 pairs span all 11 shape
coordinates. With the specified illustrative covariance a smooth
0.05 log10²(R/kpc) difference gives a linear margin of 1.264 before
removing the quadratic and below 1e-10 afterwards. An added 0.03 dex
feature at 5 kpc leaves 2.086 after this projection. These values check
the estimator and have no observational significance.

## Cancel a common quadratic within each pair

For each triplet let p be the product of the two adjacent log-radius
intervals. The balanced contrast is twice the difference between
p_inner times C_outer and p_outer times C_inner, divided by the sum
of the two p values. A common quadratic cancels because each bend
responds as minus p times the quadratic coefficient. Equal products
recover the ordinary pair difference. The sum of absolute weights
remains four. A single pair still yields one statistic even when
fitting a free quadratic to the original difference consumes all
available information. The balanced statistic changes the estimand
and weights unequal spans differently. A cubic trend can survive.

The output includes the individual balanced gaps, marginal standard
deviations and a joint analysis with the propagated ring covariance.
The 13-ring synthetic check gives rank 10 and a margin below 1e-10
for the smooth example, rising to 2.086 with the local feature.
Agreement with the globally projected result follows from spanning
the full quadratic-free space in this example. Do not assume such
agreement on a sparse set of matched pairs.
