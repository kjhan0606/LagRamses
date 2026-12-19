# QUMOND restart with new stars and local gas refinement

Grammar 1791645 ran the 19-field binary from [1791623](../peak_qpp_pop_1791622/)
with four MPI ranks. All three snapshots contain exactly the stored
stellar source record from the q_PP ΛCDM snapshot of
[1790530](../peak_qpp_identity_1791627/). The driver at 06f346ae
also checked the source mode (127), the range and variation of the
target tracers in the three saved states,
the minimum birth level (7), the early gas refinement level and
fraction (7 and 0.5), and the prescribed source width (two L7 cells).

The dense box started at redshift 49 and evolved through 160 equal
intervals of 0.0025. At step 80 the box contained 33 stellar particles.
Both the continuous calculation and the continuation from step 80
reached a = 0.02025365478161459 with 69 star particles and no black
holes. After sorting by grid coordinates and stellar IDs we found
the same mesh topology, IDs and stored stellar progress indicators.

For each field on each level, divide the maximum absolute difference
by the largest absolute value in the continuous calculation on that
level, with a denominator floor of 10⁻³⁰. The table gives the maximum
over those levels and any components of the field. Stellar quantities
use all star particles together.

| Quantity | Maximum normalized difference |
|---|---:|
| Gas density | 1.36 × 10⁻¹³ |
| Gas momentum | 3.48 × 10⁻¹⁰ |
| Target mass density | 1.35 × 10⁻¹³ |
| Acceleration | 5.18 × 10⁻¹⁴ |
| Stellar velocity | 1.00 × 10⁻¹² |
| Stellar mass | 1.39 × 10⁻¹⁶ |

This test measures restart reproducibility on a synthetic mesh.
The identity check cannot establish whether stars used a particular
feedback channel. The test does not measure gravitational accuracy
in a galaxy. The snapshots at
`/gpfs/kjhan/RAR_QUMOND/runs/peak_pop_restart_1791645` are inputs to
the follow-up study of birth metallicities and energy history. Run
`sha256sum --strict -c artifacts.sha256` to check the compact record.
