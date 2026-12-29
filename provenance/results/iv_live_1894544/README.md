# First step with shared gas in DDO 154

Grammar job 1894544 ran three short lagRamses calculations under the
[registered settings](../../iv_live_design.md). All branches use the
same gas density, pressure and three velocity arrays. The two QUMOND
fields differ only in their component normal to the disc. The Newtonian
branch includes the fixed NFW density. A uniform field cancels in its
freely falling frame.

| Branch | Time (Myr) | Relative L2 error vs initial force | Relative L2 difference vs updated force |
| --- | ---: | ---: | ---: |
| [Weak](weak/report.json) | 0.09858657 | 8.28e-14 | 1.28e-4 |
| [Strong](strong/report.json) | 0.09859039 | 6.69e-14 | 2.41e-4 |
| [Halo](halo/report.json) | 0.09858895 | 3.26e-14 | 3.69e-5 |

The force in the first dump uses the density before the gas update.
Its agreement with the independent discrete reference verifies that
the compiled uniform solver uses the specified field. The updated
density gives a different field. The two calculations use the same
stencils, so this check cannot assess discretization or box errors.

The initial strong minus weak contrast in D from gravity is −0.15574
dex, while that from rotation vanishes by construction. At step one
the latter is still only +1.14e-7 dex. Both radial windows are deep
in the low acceleration regime. Neither the magnitude nor the sign
of this early velocity change predicts the relaxed response.

Mass discrepancies are below 3e-16. All three runs have positive
density and internal energy at step one. The raw dumps were temporary
on the compute node. The snapshot checksums record what was read.
Verify the compact archive with `sha256sum -c artifacts.sha256`.
The separate inputs manifest references initial conditions and the
pinned build on Grammar.
