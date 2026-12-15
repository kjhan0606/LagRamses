# IC 5152 exploratory inputs

Use [LVHIS map 078](../lvhis_na_inputs/README.md), the 1.97 Mpc [survey distance](https://www.narrabri.atnf.csiro.au/research/LVHIS/), [IRAC P1, P2 and P3](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/IC5152.html) and the IRSA S4G query described for [NGC 1313](../ngc1313_inputs/README.md) with the name IC5152. The selected radii are 88, 168, 248 and 104, 184, 264 arcsec, from [the wider survey test](../lvhis_na_1759984/screen.csv). Preserve the 0.05 dex maximum over all 33 opposed pairs in a triple. Keep velocities sealed.

Compute both origins from sky coordinates. Use a 31.25 pc deposition grid and uniform area sampling within each radio pixel. Compare 16 kpc with 128 and 256 cells per side, then 32 kpc with 256 cells at the coarser physical spacing. Use four samples per pixel axis and check the pixel-centre approximation separately. The adopted scale heights of 300 pc for stars and 200 pc for gas are modelling assumptions.
