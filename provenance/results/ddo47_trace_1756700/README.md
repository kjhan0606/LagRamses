# DDO 47 diagnostic Lagrangian regions at high stellar M/L

Grammar 1756700 at ca0f89ef verified the original parent inputs and reproduced the IDs, ranks and masses of the [12 candidates](../ddo47_parent_1756650/README.md) from the historical catalogue. This is the V-band M/L 2 scenario only. The shared-anchor code uses one nominal mass here. There is no common range across the three M/L scenarios.

The [existing screen](products/shortlist.csv) requires five bracketed profiles, centre offsets at most 0.1 R200c, absolute fractional mass shifts at most 0.05 and a listed comparable neighbour farther than 3 R200c. Ten candidates exceed the centre threshold. Two pass.

| Group | Maximum offset / R200c | Maximum mass change | Equivalent counts across centres | Traced cells |
| --- | ---: | ---: | ---: | ---: |
| 973 | 0.0534 | 1.93% | 492.72–502.41 | 851 |
| 1059 | 0.0820 | 0.22% | 509.49–511.25 | 770 |

The original 500-particle cut applies at the HOP centre. As an additional sensitivity check, all four alternative centres take 973 below that floor. Only 1059 stays above it for [all five definitions](products/center_sensitivity.json). Prefer 1059 for a technical rehearsal while preserving the original ranking.

[973](products/points_g973.txt) and [1059](products/points_g1059.txt) contain initial cell centres for the union of HOP members and particles inside three provisional virial radii. The parent map infers cells from early particle positions. The cell coordinates round-trip and contain the two-radius trace. This establishes neither a sufficient buffer nor a clean zoom. No inner forces or population frequencies can be inferred from these marginal counts. The fiducial M/L 1 still needs the finer parent.
