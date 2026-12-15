# DDO 133 gravity resolution in a fixed tracer experiment

Grammar 1754134 (f16ad99) computed the [periodic fields](../ddo133_gravity_refine_1754134/products/checks.csv) at 1024 cubed. The 256 and 512 reproductions agree with stored fields to within 3.3e-14 of their peaks. The highest resolution subdivides existing mass pixels and adds no observational detail. Grammar 1754162 (4851987) used the fields with the fitted gas profile and [previous tracer settings](../ddo133_standard120_1754160/).

At 120 Myr on 88–186 arcsec with 1 arcsec spacing and 128 azimuths the six-ring complex QUMOND minus DC14 contrast changes by 0.06235 km/s from 256 to 512 and 0.01465 km/s from 512 to 1024. Its final norm is 2.273 km/s. The last change is 0.01204 km/s on 76–198 arcsec and 0.01651 km/s on the original domain with doubled gas resolution. The force mesh test leaves radial boundaries, gas resolution, periodic box size and the physical response history as separate uncertainties. It does not test lagRamses AMR.

[All epochs](products/comparison.csv) · [Complex coefficients](products/rings.csv) · [Integration checks](products/audit.csv)
