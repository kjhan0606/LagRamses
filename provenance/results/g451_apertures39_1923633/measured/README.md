# Gas mass at the two G451 density peaks at redshift 39

The difference between the enclosed gas masses depends on where we
centre the sphere. At the ΛCDM peak, the lower bound in ΛCDM exceeds
the upper bound in QUMOND at 2, 4 and 8 proper kpc. At the QUMOND peak
the bounds overlap at each of those radii. The [gas census](../../g451_overdensity_1924011/measured/resolution.json)
counts whole cells by their centres. The bounds include either only cells
entirely inside the sphere or all cells that intersect it. They describe
the aperture boundary alone. They do not measure the uncertainty in
the gravity solver or the effect of changing the initial conditions.

| Centre of 8 kpc sphere | ΛCDM gas mass | QUMOND gas mass |
| --- | ---: | ---: |
| ΛCDM gas peak | 1.239 [1.169, 1.310] | 0.845 [0.792, 0.899] |
| QUMOND gas peak | 0.864 [0.809, 0.920] | 0.845 [0.780, 0.924] |

Masses are in billions of solar masses. The positions refer to gas
inside the region selected in the original parent volume. Neither
simulation contains stars or sinks at this epoch.

## Extent of the high resolution region

[Job 1923633](accounting.psv) used both centre coordinates in the same
ΛCDM snapshot. Its [particle counts](comparison.json) reproduce all 12
earlier counts from 0.25 through 8 proper kpc. Both positions enclose
only fine CDM through 8 kpc. At the ΛCDM peak this holds through 20.87
kpc, where the sphere contains 3,813,221 fine particles. At the
coordinates of the QUMOND peak the enclosed coarse CDM mass fraction
is 5.88 per cent at 12 kpc, 14.29 per cent at 16 kpc and 21.77 per cent
at 20.87 kpc. QUMOND itself has no CDM.

These spheres sample the surrounding gas before a disc forms. The large
particle count at a fixed radius cannot establish a million particles
inside a halo. The [bound for spheres at 200 times the critical density](../../g451_overdensity_1924011/measured/)
is 183,902. The stellar centre and CDM census must be measured again
when a galaxy forms. Run `python3 -IsB verify.py` here to check the
two archived tables.
