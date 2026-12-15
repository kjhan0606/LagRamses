# DDO 168 stellar normalization sensitivity

Grammar 1755727 at 193b134 keeps the [IRAC profile, gas and geometry](../ddo168_field_1755705/README.md) fixed on the 32 kpc, 256³ mesh. We apply the two stellar masses in [Johnson et al. 2015](https://arxiv.org/pdf/1504.06673#page=4), scaling flux-derived masses from 4.3 to 4.25 Mpc. Table 1 and the text on page 25 interchange the method labels. We use both log masses 7.73 and 7.77 without assigning them to methods. These test values give effective M/L 0.251 and 0.276 in our aperture. Their use does not resolve the difference from the original M/L 0.5 estimate. The linked case updates the NFW halo using the new stellar mass. The fixed case retains the original halo.

All eight gaps at 46.5 degrees remain negative. At 63 degrees the natural and robust reductions give opposite gap signs. Mass and mesh changes were tested separately.

[Accelerations in m/s²](products/accelerations.csv) · [Bends and masses](products/bends.csv)
