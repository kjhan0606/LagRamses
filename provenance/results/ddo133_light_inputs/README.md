# DDO 133 photometry before the gravity calculation

Use the [registered UGC 7698 mosaic, foreground mask and P3 ellipses](../ddo133_public_inputs/README.md)
from [IRSA](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/UGC07698.html).
The [catalogue row](catalog_sky.csv) comes from [IRSA TAP](https://irsa.ipac.caltech.edu/TAP/sync).

```sql
select object,ra,dec,sky1,ssky1,esky1,mag1,sma1_25p5,pa1_25p5,ellip1_25p5
from s4gcat where object='UGC07698'
```

Use the mean sky level from sky1. Vary the entire sky by plus and
minus esky1, the [large scale noise](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/gator_docs/s4g_colDescriptions.html).
The pixel dispersion ssky1 does not measure the error in a uniform
background. Treat the shifts as sensitivity cases without assigning
probabilities. Compare the P3 centre with the catalogue and with
[the position in Iorio et al. Table 2](https://arxiv.org/html/1611.03865#S4.T2).
Use the linear tangent plane for the mosaic, with P3 pixel coordinates
counted from one. Fill masked or absent samples with the signed mean
intensity in each 2 arcsec elliptical annulus.

Compare the resulting flux with the uncorrected P3 curve of growth.
Separately report corrected P3 fluxes. Test the 25.5 mag aperture,
154 arcsec, the last shell edge at 170.5 arcsec, two intermediate
radii, and the last P3 aperture. For the signed outer flux above
170.5 arcsec, subtract aperture responses to a common sky shift.
No optical or H I velocities enter the analysis. The next calculation
will preserve the distinction between the inner shells and a possible
outer continuation. No sky perturbation by itself measures stellar mass.
