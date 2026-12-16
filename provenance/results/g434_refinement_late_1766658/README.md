# Refinement cost and dense gas at later Group 434 epochs

Grammar job 1766658 verified the generic checkpoint runner on the
existing QUMOND z = 94.52 checkpoint from job 1764616. The gas
mass and volume fractions, rank-local refinement projections,
occupied levels and allocation reproduce job 1765889 exactly.
The updated snapshot summary additionally includes the independently
checked gas mass and volume fractions for four, eight and sixteen
cells per gas-only Newtonian Jeans length.

The same fixed-state calculation is queued on the two later QUMOND
checkpoints.

| Nominal redshift | Verified checkpoint dependency | Grammar job |
| ---: | ---: | ---: |
| 65.7 | 1765639 | 1766661 |
| 49 | 1765640 | 1766662 |

Each job requests two Grammar CPU cores, 10 GiB and at most 25 minutes.
The jobs read existing snapshots, verify their manifests and write
small JSON summaries. No simulation snapshot or backup is written.
The summary includes gas mass fractions above 0.1 and 1 hydrogen atom
per cubic centimetre and an estimate of rank-local refinement cost.

The cost assumes fixed gas density and sound speed, and the existing
ownership. Ghost cells, balancing, subsequent regridding and dynamical
changes are outside the estimate. The Jeans length is a Newtonian
gas-only reference, so the result does not by itself establish the
resolution of QUMOND collapse. Use the density locations, gas-tag bounds
and temporal contraction diagnostic together when selecting a region
for the three-resolution branch.
