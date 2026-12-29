# Motion of the gas selected at the initial redshift in G451

The [fixed-volume analysis](../g451_region_history_1860287/README.md)
sums all gas present at the initial positions of 2,015 particles from
a ΛCDM halo. Gas flows across the boundaries of those cells. To follow
initially selected gas we used the existing scalar on the larger padded
mask. The mask covers 30,902,928 cells at level 12. The smaller set of
2,015 parents covers only 8,253,440 cells at the same resolution. No
separate tracer for the smaller set was evolved.

Grammar job 1891778 verified identical initial mask values and offsets
at redshift 99. The [analysis](../../tools/g451_tracer.py) uses the
model-specific gas density to weight the marked cells. At each later
epoch the tracer density in a leaf multiplied by the leaf volume gives
the mass from the initial selection. The analysis sums all contributions,
including partially mixed gas. Both models conserve the tracer mass
relative to the initial integral within a fractional tolerance of
$10^{-6}$. There are no stellar births or sinks at the measured epochs.

## Radius and centre of mass

We measure the mass-weighted rms radius around the instantaneous centre of
the tracer in comoving coordinates. A uniform cubic leaf of width $d$
contributes $d^2/4$ to the mean squared distance in addition to the
squared distance of the leaf centre. The tracer lies in the central
half of the box to within a mass fraction of $10^{-12}$. Its centre
therefore needs no correction for periodic wrapping. The displacement
is relative to the initial mass centroid in each model.

| Redshift | Model | Change in comoving rms radius | Proper rms radius (kpc) | Centroid shift (comoving kpc/h) |
| ---: | --- | ---: | ---: | ---: |
| 99.000 | ΛCDM | 0.0000% | 14.904 | 0.000 |
| 99.000 | QUMOND | 0.0000% | 14.986 | 0.000 |
| 84.471 | ΛCDM | -0.1735% | 17.407 | 9.078 |
| 84.471 | QUMOND | 0.0038% | 17.534 | 0.599 |
| 71.082 | ΛCDM | -0.3974% | 20.594 | 20.780 |
| 71.082 | QUMOND | 0.0169% | 20.793 | 2.845 |
| 58.832 | ΛCDM | -0.6905% | 24.738 | 36.174 |
| 58.832 | QUMOND | 0.0495% | 25.059 | 8.915 |
| 48.982 | QUMOND | 0.1126% | 30.016 | 21.588 |

Both proper radii increase between successive outputs. By redshift
58.832 the ΛCDM tracer has expanded less than the Hubble flow since
redshift 99. The QUMOND tracer has expanded slightly more. The
comoving centroid also moves farther in ΛCDM. The small positive
change in QUMOND needs a resolution test before physical interpretation.
The QUMOND row at redshift 48.982 has no ΛCDM counterpart yet.

## Overlap at common resolution

For each model we integrate the tracer mass onto the same $256^3$ grid
and normalize by the total tracer mass. Each base cell spans
$25/256\,h^{-1}\,{\rm Mpc}$ in comoving coordinates. The sum of the
smaller normalized mass at each position gives the overlap. Sorting
both arrays by mass before comparing them gives the maximum overlap
under any permutation. Sorting removes all positional information.
A high ranked overlap alone cannot identify descendants.

| Redshift | Overlap at fixed coordinates | Ranked overlap |
| ---: | ---: | ---: |
| 99.000 | 97.919% | 98.144% |
| 84.471 | 96.909% | 97.698% |
| 71.082 | 95.549% | 97.175% |
| 58.832 | 93.986% | 96.467% |

The initial mask is identical in both runs. Different initial densities
already give less than complete overlap. At redshift 58.832 the spatial
overlap remains high, but the deficit is larger than the deficit after
ranking. Part of the difference therefore depends on position. The
overlap does not measure how much gas will end up in either galaxy.

Both zooms share the phases of the primordial fluctuations. The
transfer functions, matter content, expansion histories and force
laws differ. The [Newtonian control](../g451_fixed_1891706/README.md)
uses the same gas fields and background as the QUMOND run. The
present measurements cannot isolate the effect of the force law or
predict the frequency of galaxies in either cosmology.

## Reproducibility

The [input list](snapshots.txt) identifies seven existing checkpoints.
The [results](history.json) also give the tracer-weighted gas density
contrast relative to the cosmic mean and the mass fraction in cells
above that mean. Gas densities refer to native leaf cells. Moments
can depend on numerical mixing and refinement. No spatial convergence
is claimed. The code cross-checks the first QUMOND epoch against
independent mass integrals in job 1891706. The job created no snapshots.
Use "sha256sum --strict -c artifacts.sha256" for the compact archive.
