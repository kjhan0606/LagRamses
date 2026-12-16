# Matched stellar and atomic gas apertures before velocity access

Grammar 1763973 at 96a1ad3e used the registered [S4G photometry](../vla_angst_light_1763831/README.md) and both [VLA integrated maps](../angst_mass_1763960/README.md). No observed velocities were opened. The [script](../../tools/angst_star.py) sums the signed light over projected pixels with a local WCS area and the same solar AB magnitude (6.02) as hgq.py. It assumes a constant stellar mass-to-light ratio of 0.5 in solar units at 3.6 microns. Atomic gas includes helium with a factor of 1.33. Neither component receives an extra inclination correction.

In each 8 arcsec elliptical annulus we fill masked area using either the area-weighted mean or the pixel median of the surviving light. Shift the sky coherently by plus or minus the scaled median absolute deviation of the 145–185 arcsec sky sectors. The [ranges](ranges.csv) retain the extremes over eight disc geometries, both fills, both sky shifts and both gas weightings, pairing the two tracers at identical geometry before forming each ratio. These are sensitivity ranges. They exclude changes in stellar population, extinction, extended light in the background region, missing gas and uncertainties in the conversion factors. [Individual apertures](stars.csv) give masses in solar units. No gas comparison was made at 136 arcsec.

| Galaxy | Gas / stars inside 40″ | Inside 72″ | Inside 104″ | Largest sky effect at 104″ | Largest fill effect at 104″ |
|---|---:|---:|---:|---:|---:|
| DDO 99 | 0.764–0.932 | 0.952–1.177 | 1.191–1.630 | 9.38% | 0.46% |
| DDO 190 | 0.865–0.900 | 1.089–1.158 | 1.222–1.321 | 2.44% | 0.69% |

At the adopted ratio, the enclosed stellar mass exceeds the atomic gas mass at 40″ and falls below it at 104″ in every tested case. For another constant mass-to-light ratio U, multiply every gas-to-star ratio by 0.5/U. Thus at U = 0.7 the 104″ interval straddles unity for DDO 99 and lies below unity for DDO 190. The change of dominant enclosed component depends on the stellar calibration.

Use the sky and stellar normalization variations in the field calculation. Preserve the gas outside the last aperture, including the extended DDO 99 disc. Enclosed mass ratios alone cannot determine radial forces in a disc, whether the three radii have comparable baryonic accelerations, or whether the gravity models are distinguishable. These results do not modify the radius or velocity selection.

Verify with `sha256sum -c artifacts.sha256`.
