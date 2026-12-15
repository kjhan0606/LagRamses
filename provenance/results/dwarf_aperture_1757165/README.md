# Particle coverage at the seven DDO 47 force radii

Grammar 1757165 used c8ce868d and the same z=0 256³ parent as the [three-radius measurement](../dwarf_aperture_1757146/README.md). The seven positions in ddo47_outer.py span 120 to 210 arcsec in steps of 15 arcsec (0.378 kpc at 5.2 Mpc). Every one of the 12 ranked groups has at least one empty spherical shell for every centre definition. The five centre definitions probe sensitivity within each group. They do not increase the sample size.

| HOP centre | 120–135 | 135–150 | 150–165 | 165–180 | 180–195 | 195–210 |
|---|---:|---:|---:|---:|---:|---:|
| 973 | 1 | 0 | 1 | 0 | 0 | 0 |
| 1059 | 0 | 1 | 0 | 0 | 1 | 0 |

The headers give angular boundaries in arcsec. Entries count particles in (lower, upper]. The two groups passed the earlier centre and isolation screen. The six shells together reproduce the counts over the two broader shells for all 60 centre choices. The sparse sampling limits any inference about radial structure. An empty shell can have a nonzero gravitational field from matter elsewhere.

Retain both groups for zoom tests. At the same physical radii, compare the force and its local curvature at successive resolutions, checking centre shifts and low-resolution contamination. A populated shell alone cannot establish force convergence. Do not rank zoom candidates by agreement with either gravity model.

The 256³ ranking covers only the DDO 47 high M/L diagnostic. Job 1757166 depends on 512³ trace 1756990. It applies each eligible target's angular grid to each distinct ranked group once per centre, combining duplicate photometric scenarios. The DDO 52 triplet uses 36, 72 and 108 arcsec at 10.3 Mpc. DDO 133 uses 110 through 165 arcsec in steps of 11 at 3.5 Mpc. DDO 154 uses 120 through 300 arcsec in steps of 30 at 4.04 Mpc. No observed velocity file enters this calculation.

[Shell counts](products/intervals.csv) · [Centre comparisons](products/centres.csv) · [Checks](products/check.txt)
