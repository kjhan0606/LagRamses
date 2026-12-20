# How distance affects the WALLABY pair selection

The [previous search](outer_imaging_2026-12-21.md) left five galaxies
without independent distances. We now have stellar maps for all five.
Three lack the required angular coverage or resolution once the stellar
orientation enters the test. For NGC 4713 and NGC 5054, the Newtonian
baryonic force fails the match at every sampled distance that permits
the two physical radii. None of these statements assigns a distance.
No observed rotation speeds, velocity fields or line cubes were used.

## Image support

[Grammar 1798839](results/rar_outer_dist_1798839/) checked the
[plan](outer_distance_plan_2026-12-21.md) on 27 stable H I pairs.
For comparison, we included the nine pairs in NGC 5105 and NGC 4897.
The code reproduced the earlier angular decisions, nominal force
mismatches and extrema over the mass box for all nine at their adopted
distances. It then processed all seven hosts over the same distance grid.

| Galaxy | Stable H I pairs | Joint pairs | Most favourable common mismatch (dex) |
|---|---:|---:|---:|
| UGC 08053 | 1 | 0 | — |
| NGC 4765 | 1 | 0 | — |
| NGC 4713 | 6 | 3 | 0.21436 |
| UGC 08155 | 4 | 0 | — |
| NGC 5054 | 6 | 3 | 0.22174 |
| NGC 5105 (control) | 3 | 1 | 0.14227 |
| NGC 4897 (control) | 6 | 6 | 0.22608 |

[Coverage](results/rar_outer_dist_1798839/masks.csv) ·
[Photometry at a reference distance of 40 Mpc](results/rar_outer_dist_1798839/photometry.csv) ·
[Limits](results/rar_outer_dist_1798839/limits.csv) ·
[All trials](results/rar_outer_dist_1798839/scan.csv)

NGC 4765 and UGC 08155 have only five and three opposing pairs of
rays respectively where seven are required. UGC 08053 has eleven
but its 28 arcsec separation falls short of the required 28.69 arcsec.
Its S⁴G aperture includes about 86% of the catalogue stellar flux.
Allowing one favourable geometry and mesh gives zero mismatch for
some masses in UGC 08053. A common mass scaling across orientations
and meshes still leaves at least 0.04582 dex on the sampled grid.
A finer image would not by itself establish a match.

## Distance and mass scaling

For a fixed angular distribution, inferred stellar and atomic masses
scale as D² in our nearby approximation. If the vertical dimension
also scales with D, the D² factor in the force denominator cancels it.
The [code](tools/rar_outer_dist.py) doubled distance, box size, both
heights and all linear dimensions, multiplying the masses by four.
The resulting component accelerations agree on the 384³ mesh at
relative tolerance 10⁻¹⁰ with absolute tolerance 10⁻²² m s⁻².

Next we fixed the heights at 0.30 and 0.20 kpc. The physical box
scaled with D so that the cell size in arcsec stayed fixed on each
of the four grids. We used 28, 30, 32, 34, 36, 38, 40, 45, 50, 60,
70 and 80 Mpc. We kept only distances allowing R₁ > 7 kpc and
R₂ − R₁ ≥ 2 kpc. The table gives the minimum over pairs and permitted
trial distances. At each pair and distance we minimized the maximum
absolute log₁₀ force ratio over two orientations and four meshes.
The ratio depends only on x = (stellar M/L divided by 0.5) divided by
the gas factor. The allowed range is 0.5 to 1.75. Each ratio constraint
gives two linear inequalities in x. We intersected their solution
intervals, checked a witness and bisected the tolerance. The largest
change in that minimum for any one joint pair across the sampled
distances was 0.00992 dex. The test does not bound the variation
between trial distances or outside the sampled range.

These calculations use fixed mass maps, a single radial M/L and no
molecular component or survey flux correction. The two-threshold
coverage and force screen cannot rule out an alternative mass map
or a different radius selection. We keep the velocities closed.

## Additional imaging inputs

The [input manifest](outer_more_sources_2026-12-21.sha256) is relative
to the RAR data directory. IRSA supplies the 3.6 μm P1 mosaic, P2 mask
and P3 fixed-ellipse profile for
[UGC 08053](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/UGC08053.html),
[NGC 4765](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC4765.html),
[NGC 4713](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC4713.html),
[UGC 08155](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/UGC08155.html)
and [NGC 5054](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC5054.html).
The [IRSA TAP](https://irsa.ipac.caltech.edu/TAP/sync) query used

```sql
SELECT object,ra,dec,sky1,ssky1,esky1,mag1,sma1_25p5,pa1_25p5,ellip1_25p5
FROM s4gcat WHERE object IN ('UGC08053','NGC4765','NGC4713','UGC08155','NGC5054')
```
