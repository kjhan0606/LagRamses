# LVHIS atomic gas surface density and W1 sampling

Grammar 1761199 at a966a050 used the four [integrated H I images](../lvhis_outer_inputs/README.md) and [W1 central cutouts](../lvhis_w1_inputs/README.md). The reference fluxes are column 3 of [Koribalski et al. Table 6](https://arxiv.org/pdf/1904.09648) in Jy km/s. The PDF matches the [registered hash](../../tools/lvhis_extract.py). No spectra or observed velocities entered.

The [calculation](../../tools/lvhis_flux.py) uses each pixel's four sky corners and two spherical triangles to estimate solid angle. Divide by the solid angle of the elliptical Gaussian beam before summing. The flat column uses the constant linear pixel area for comparison. The main component has the greatest integrated flux under edge connectivity. The stable_mask flag tests whether including diagonal links preserves this exact footprint. Compare each of the [68 triples](../lvhis_origins_1761157/README.md) at the survey position and three W1 trial positions. Require every ray to land in the main H I component and separately on finite W1 pixels. This measures sample coverage only.

Each gas file stores zero-based x and y, sky area in steradians, integrated flux per pixel and face-on surface density in solar masses per square parsec. For an optically thin, flat disc the distance squared cancels between the H I mass and the deprojected area. Use [235600](../../tools/ddo154_hi_annuli.py) solar masses per Jy km/s per square Mpc of source distance and multiply by [1.33](../../tools/ddo154_hi_force.py) for helium. Keep the measured normalization. No deconvolution, molecular gas, stellar mass or opacity correction enters. Pixels outside the retained component are excluded, with no assertion that they contain no gas.

## Results

| LVHIS | Total | Main | Reference | Common H I triples | With central W1 cutouts |
|---|---:|---:|---:|---:|---:|
| 66 Circinus | 2094.60 | 1628.89 | 1624.5 | 55 | 0 |
| 30 ESO 215-G?009 | 110.52 | 110.37 | 110.1 | 7 | 7 |
| 31 NGC 3621 | 883.88 | 856.20 | 856.8 | 5 | 0 |
| 75 IC 4662 | 113.45 | 109.56 | 103.5 | 1 | 1 |

The first three columns are fluxes in Jy km/s. Main flux agrees within 0.3% except for the 5.86% excess in IC 4662. Only Circinus keeps exactly the same main mask under diagonal connectivity. A flux match alone does not establish reliable morphology. The small W1 fields were selected for centre tests. Their limited radial coverage requires wider images for the large discs. See [flux comparisons](flux.csv) and [origin counts](origins.csv).
