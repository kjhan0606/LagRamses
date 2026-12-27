# Gas at the initial coordinates of Group 451

We traced 2,015 particles from the collisionless ΛCDM parent and
selected the corresponding level-eight cells in both [initial
conditions](../g451_trace_ic_models_1802002/). Each cell spans
25/256 comoving Mpc/h. At each output we sum gas mass over the
full set of leaves covering each cell. The volume sum in every
cell equals the base cell volume exactly. The positions are fixed
in comoving coordinates. Gas can cross the cell boundaries.

| Redshift | ΛCDM density / cosmic mean | QUMOND density / cosmic mean | Cells gaining gas in ΛCDM | Cells gaining gas in QUMOND |
| ---: | ---: | ---: | ---: | ---: |
| 99 | 1.015674 | 0.999808 | | |
| 84.471 | 1.019184 | 0.999670 | 1208 | 0 |
| 71.082 | 1.023719 | 0.999190 | 1174 | 0 |
| 58.832 | 1.029672 | 0.997974 | 1155 | 0 |

Each count compares a cell with the preceding row. The cells sample
a single correlated region selected in ΛCDM. No inference about
the frequency of gas loss across galaxies follows from the counts.
The total gas mass in the selected volume changed by +1.378% in
ΛCDM and −0.1835% in QUMOND between redshifts 99 and 58.832.
The elapsed proper times were 20.01 and 50.59 Myr, respectively.
The two simulations differ in initial perturbations, expansion
history, matter content and gravity.

We repeated the measurement for [175 parent particles](../zoom_inner_origins_1804608/)
found within 20.87 proper kpc of all five centre estimates at redshift
zero. The corresponding changes were +6.192% and −0.1794%. The
selection covers the initial coordinates of the particles and
does not define a spherical aperture at high redshift.

## Where the earlier gas rings were centred

The [earlier gas profiles](../g451_followup_rings_1858863/) use
the maximum hydrogen density in gas with a tracer fraction above
one half. The tracer also marks a buffer around the 2,015 cells.
The ΛCDM maximum lies within the 175 cells at every output. The
QUMOND maximum lies outside the 2,015 cells at all three outputs.
In order of decreasing redshift, the QUMOND maximum lies 8.53,
10.12 and 40.01 proper kpc from the maximum inside the 2,015
cells. At the final output the two maxima have hydrogen densities
of 0.041208 and 0.041175 per cubic centimetre. The peak position
alone cannot establish a galaxy counterpart. No stars have formed.

## Reproduction

Grammar job 1860287 checked the hashes of all six production snapshots,
their headers and the earlier registration data. We recovered the gas
mass and tagged mass in every cell at the first two outputs to relative
tolerance 1e-12 with absolute tolerance 1e-14. We also recovered the
tagged peak densities and the leaf counts of all six runs.
[The per-cell table](parent_cells.csv.gz) gives gas densities in units
of the cosmic mean at each epoch. [The summary](region_history.json)
includes the peak coordinates, physical separations, proper times and
all five additional centre selections. The complete checksum list
refers to the working directory
<code>/gpfs/kjhan/RAR_QUMOND/analysis/g451_region_history_1860287</code>.
The [revision](revision.txt) identifies the [analysis code](../../tools/g451_region_history.py)
and the [batch script](../../tools/g451_region_history.sbatch).
