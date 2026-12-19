# Varying the exterior at fixed interior density

Grammar 1791436 (7704a9ce) follows the [gas exchange](../peak_parent_exchange_1791420/)
at z = 48.982. We chose the q_PP example after seeing that the
choice of gas map changed the ordering of the two gravity predictions.
Here we hold the gas from the QUMOND simulation fixed throughout a
sphere and only vary the exterior. The same test at l_PP and the
reciprocal exchange are in [exterior.csv](exterior.csv).

At q_PP we measure the inward peculiar acceleration at 46.32 proper
kpc. For a Gaussian width of 1.5 mesh cells the Newtonian gas monopole
is 0.1126. The CDM term is 0.6207. Units are 10⁻¹² m/s².

| Interior held fixed | QUMOND | Gas plus CDM | Difference |
|---|---:|---:|---:|
| Whole original box | 1.0427 | 0.7333 | +0.3095 |
| 28 cells (324 proper kpc) | 0.4955 | 0.7333 | −0.2378 |
| 44 cells (510 proper kpc) | 0.6612 | 0.7333 | −0.0721 |

The decrease in the QUMOND monopole is 52.5% and 36.6% respectively.
It also decreases at widths of one and two cells. The difference from
gas plus CDM changes sign at widths of one and 1.5 cells, and stays
positive at two cells. The latter choice reduces the CDM contribution
to 0.3336. A claim of robust reversal would be unwarranted.

The spherical Newtonian gas term changed by less than 1.31e−27 m/s²
in all 96 comparisons. This cancellation applies to the monopole
only. The acceleration vector at the centre changes. The minimum gas
density exceeds 0.61 of the mean in all eight hybrid boxes. Both
unmodified maps reproduce their original gas and total QUMOND values.

At each of the two zoom centres, the experiment holds the entire gas
map fixed out to either 28 or 44 cells. We taper to the other gas map
over eight cells using a raised cosine. A correction proportional to
w(1−w) in that shell cancels the net mass change. Here w is unity in
the fixed interior and zero in the exterior. The density must remain
positive. The calculation uses the same CDM contribution throughout.
The original gas map sets the density conversion. Each direction of
exchange uses its own full periodic QUMOND solve.

These are controlled changes in the source at one epoch. The gas
outside the fixed region includes the transition shell. It changes
both the coherent Newtonian field and its spatial variation inside the
region. The calculation does not distinguish a uniform external field
from tidal effects. No rerun of the hydrodynamics is implied.

Use the surrounding mass distribution in future force reconstructions
for both zooms, and report sensitivity to the domain. This test uses
a coarse periodic box and artificial exteriors. It does not measure an
effect in a galaxy or the significance of a difference between models.
Run `sha256sum --strict -c artifacts.sha256` to verify the archive.
