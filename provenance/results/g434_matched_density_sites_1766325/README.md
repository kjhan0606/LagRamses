# High-density sites in the matched redshift 94.52 Group 434 histories

Grammar job 1766325 completed in 1 minute 54 seconds with exit 0.
It reads the registered redshift 99 level-8 GRAFIC initial densities and
the gas densities of the same two checkpoints used by comparison
1765213. It conservatively projects AMR gas mass to the common
256 cubed parent mesh. The initial refinement mask selects the same
15,116 Eulerian cells for both histories and every comparison.
All input and output checksums passed. The analysis wrote no snapshots.

| Cross-history diagnostic within the common mask | z = 99 | z = 94.52 |
| --- | ---: | ---: |
| Pearson coefficient of the baryon contrasts | -0.228 | -0.232 |
| Peak separation in parent cell widths | 24.10 | 23.60 |
| Peak separation in physical kpc | 34.95 | 35.82 |
| Shared cells in the 152 highest-density cells per history | 0 | 0 |
| Shared cells in the 756 highest-density cells per history | 4 | 5 |
| Shared cells in the 1512 highest-density cells per history | 57 | 66 |

At the matched endpoint, the highest-density parent cells in the
two histories have densities of 1.19309 and 0.999597 times their
respective cosmic baryon means in LCDM and QUMOND. The QUMOND
ranking concerns a diffuse field. Within each history the initial
and endpoint density contrasts have correlations of 0.99993 and
0.92992, respectively. Of the top 152 cells each history retains
151 and 130 positions from its own initial ranking. These are
position counts, not identifiers for fluid elements. The expected
intersection for independently randomized cell labels in the JSON
is a descriptive baseline. It supplies no p-value for spatially
correlated cells.

The two ICs use the same primordial phase realization but different
baryon transfers and cosmological backgrounds. The weak spatial
overlap already exists at the initial epoch. The initial zoom mask
comes from the standard-model target. It does not identify a common
collapsed object or certify the same material membership in the
two models. These diagnostics are coarse Eulerian comparisons
before collapse. Halo or galaxy identity requires separate tracing
of the gas and particle origin during subsequent evolution.
