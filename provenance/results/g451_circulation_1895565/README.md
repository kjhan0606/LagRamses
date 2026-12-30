# Circulation in the fourth G451 pair

The gas shows no evidence of rotational support between 0.25 and
8 proper kpc at redshift 48.982. Grammar 1895565 repeated the
[arc integration](../g451_circulation_1895561/) on the two outputs
used in the [paired comparison](../g451_pair_update_1890162/).

| Model | Distinct centres | Rings | Maximum absolute circulation speed (km/s) | Rings allowing both projected signs |
| --- | ---: | ---: | ---: | ---: |
| ΛCDM | 2 | 12 | 0.03472 | 12 |
| QUMOND | 4 | 24 | 0.00158 | 24 |

The [table](rings.csv) gives the line integral of the velocity divided
by circumference and a separate density-weighted speed. Circulation
falls below both the rms proper radial speed and the azimuthal
dispersion in every ring. Changing the viewing azimuth can reverse
the first cosine coefficient of the planar velocity in each case.
This result concerns the gas before a disc forms. It gives no
measurement of the second harmonic of an H I velocity map.

The [summary](summary.json) records the numbers of rings. The
[batch script](job.sbatch) checks the parent snapshots and reproduces
the 64-ray sampling before integrating along the arcs. Run
`sha256sum --strict -c artifacts.sha256` here to check the archive.
