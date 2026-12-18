# Can a mesh boundary change a DDO 52 mock classification?

Grammar 1775812 kept each [recovered mock](../ddo52_natural_score_1765015/)
fixed. We verified the original recovery hashes and reproduced the
single-pair results on the 36 paired noise seeds. The original bands
selected only the injected family for 19 QUMOND and 14 NFW injections.
The [earlier sensitivity test](../ddo52_common_shape_1775468/) moved
the mock estimates with the prediction centres. Here only the predictions
move. The pressure-corrected estimate and both calibrated half-widths
stay fixed. The measurement is the log acceleration at 72 arcsec minus
the linear interpolation in log radius between 36 and 108 arcsec.

A decision has four possible outcomes. The measurement falls within
neither band (0), QUMOND alone (1), NFW plus baryons alone (2), or
both (3). A variable decision takes more than one value over the listed
settings. An always-correct decision selects the injected model alone
at every setting. Counts refer to the same 36 seeds in each column.

| Settings | Cases | Variable Q | Variable NFW | Always correct Q | Always correct NFW |
|---|---:|---:|---:|---:|---:|
| Enclosing blocks, 125 pc | 4 | 0 | 0 | 18 | 14 |
| Include crossing boundaries, 125 pc | 8 | 2 | 2 | 18 | 12 |
| Enclosing blocks, 250 pc | 4 | 0 | 0 | 20 | 12 |
| Include crossing boundaries, 250 pc | 8 | 1 | 8 | 20 | 5 |
| Enclosing blocks, both spacings | 8 | 2 | 2 | 18 | 12 |
| Include crossing boundaries, both spacings | 16 | 3 | 10 | 18 | 5 |
| Enclosing blocks, both maps and all NFW settings, 125 pc | 72 | 4 | 5 | 17 | 10 |
| Enclosing blocks, both maps and all NFW settings, both spacings | 144 | 5 | 10 | 17 | 6 |

The first six rows use the natural map and zero offsets for the NFW
prescription. The four [crossing boundaries](../ddo52_edge_1775604/)
use x or y limits of 3.5 or 5 kpc and interpolation at leaf centres.
No tested setting selected only the wrong family. This reflects frequent
overlap. For example, 20 NFW mocks passed both models in all 144 settings.
If each family can use any of those settings independently, 26 NFW mocks
pass both models and 10 pass NFW alone. The latter count differs from the
six that pass NFW alone at every setting.

Keep the entire measured region inside the finest block and repeat the
test at more than one spacing. Even with that restriction the statistic
alone often leaves the models indistinguishable. This exploratory test
reuses the original calibrated widths. It does not establish 90 per cent
coverage for shifted predictions. No observed velocities or new mock
cubes entered the calculation. Each noise pair represents one synthetic
setup for a single galaxy.

[Per-seed outcomes](calls.tsv) and [counts](summary.json) use the codes
above. The any_candidate column takes the union of the two acceptance bits
over settings. Run sha256sum -c artifacts.sha256 here.
