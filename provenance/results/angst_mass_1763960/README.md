# Integrated H I and enclosed map mass before velocity access

Grammar 1763960 at 97b6b7dd uses only the [registered moment-zero and column products](../angst_hi0_1763900/README.md). [Ott et al. (2012), Section 3 and the data product description](https://arxiv.org/pdf/1208.3737#page=28) state that the integrated maps already include the primary-beam and residual flux corrections. We apply neither again. [Table 4](https://arxiv.org/pdf/1208.3737#page=44) provides integrated interferometer fluxes and comparison single-dish values. Only the flux and mass columns are used. The observed kinematics remain sealed.

The [calculation](../../tools/angst_mass.py) uses the optically thin conversion in equation 2 with the project's DDO 154 coefficient of 235,600 solar masses per Mpc² per Jy km/s. The paper rounds the coefficient to 236,000. The signed sum uses all finite pixels on each intensity map with the AIPS beam and native m/s scaling. The [mass table](masses.csv) also gives the positive sum, the intersection of positive maps and the mass obtained from integrating column density over physical area. Both products trace the same measurements. The helium convention is 1.33 times the hydrogen mass, excluding molecular and ionized components.

At each S4G geometry the [apertures](apertures.csv) enclose pixels inside the projected ellipse. The [ranges](ranges.csv) span all eight geometries per weighting. There is no extra inclination factor in the sum over projected pixel solid angles. Missing data are omitted. These are masses detected on the maps, with no correction for undetected material.

Natural weighting gives 29.27 and 22.36 Jy km/s for DDO 99 and DDO 190. The offsets from the interferometer values are −1.46 and −0.63 percent. In both cases the natural column and integrated maps agree in mass to within 0.06 percent. The tabulated single-dish values differ substantially in opposite directions. We do not rescale either map to those values.

Across both weightings and eight geometries, the 104 arcsec ellipse encloses 30.0–39.3 percent of the detected H I in DDO 99 and 86.0–87.5 percent in DDO 190. Keep the outer gas in both field solutions and test sensitivity to the map boundary, especially for DDO 99. These fractions do not measure the force error or select a gravity model.

Verify with `sha256sum -c artifacts.sha256`.
