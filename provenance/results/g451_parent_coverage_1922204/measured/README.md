# Which gas does the G451 tracer select?

The tracer covers 3.714 times the volume of the 2,015 original
Lagrangian cells in the two zooms with common input fields. The
buffer occupies 73.1 per cent of the marked volume. A high fraction
of tagged gas around a stellar association can identify gas from
the buffer. The fraction alone cannot establish a common origin
for two galaxies.

## Initial volume

[The generator](../../g451_l13_ic_pair_1912083/) counted the marked
cells at redshift 99. The [coverage calculation](coverage.json)
checked every descendant of all 2,015 parent cells against both
masks at each level. Each level-8 cell has 4,096 descendants at
level 12 and 32,768 at level 13. For each initial grid we divided
the marked count by the number of descendants in the original
cells. Both ratios are equal because each count increases eightfold.
The fractions describe comoving volume before gas transport.
Mass fractions also depend on density.

| Finest initial level | Descendants of the 2,015 cells | All marked cells |
| ---: | ---: | ---: |
| 12 | 8,253,440 | 30,650,861 |
| 13 | 66,027,520 | 245,206,888 |

The [reader links](links.txt) distinguish the refinement request
from the gas tracer. The L12 readers use a [terminal map](../../../tools/g451_grafic_cutoff.py)
filled with zeros to stop initial refinement at level 12. The
level-11 map requests the level-12 cells. The passive scalar at
level 12 has the same digest as the original untruncated map.
The [L13 readers](views.sha256) use the level-12 map to request
level 13. The level-13 tracer also matches the corresponding mask.
We checked the tracer in GRAFIC field 13 for ΛCDM and 14 for QUMOND.
The L12 inputs come from jobs 1914121 and 1914122. The L13 inputs
come from the first-step jobs 1914693 and 1914869. The separately
generated original L12 zooms use different masks.

## Membership in the collisionless parent

[Grammar job 1922204](slurm.psv) measured radii in the collisionless
ΛCDM parent. The [progenitor catalogue](../../g451_parent_mass_budget_1914351/)
uses the group with the largest overlap with the final halo. We
compared the initial positions inferred from the particle identifiers
with both gas tracers at each resolution.

| Redshift | R200c in proper kpc | Parent particles inside R200c | Outside original trace | Outside full mask |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 22.78 | 413 | 0 | 0 |
| 1 | 72.04 | 1,045 | 6 | 0 |
| 0 | 115.42 | 1,341 | 0 | 0 |

At redshift 1 the six particles lie between 28.02 and 65.52 proper
kpc. All lie beyond the largest radius sampled for the rotation
curve, 20.87 proper kpc. Each mask covers every initial cell of
the parent particles found within twice R200c at all three epochs.
The comparison uses a single set of collisionless trajectories.
The evolved zooms must establish the actual distribution of the
gas and the number of coarse CDM particles inside the ΛCDM halo.

## Reproduction

The [archived checksums](artifacts.sha256) identify the three
products of the Grammar calculation. The [verification script](verify.py)
uses the archived field inventories, reader manifests, and progenitor
counts. The commands below reproduce the [summary](summary.txt) in
a checkout of the repository.

```bash
set -eo pipefail
sha256sum --strict -c bundle.sha256
python3 -IsB verify.py | cmp - summary.txt
```
