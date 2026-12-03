# NGC 7793 outer rotation curve held out of the halo fit

We fit the spherical NFW halo using only the 16 original Hα speeds at 60″–210″. The test uses five radii between 240″ and 420″ at which both Hα and pressure-corrected H I observations have corresponding lagRamses force samples. The 30″ gap between training and test is about 0.52 kpc at 3.61 Mpc. Both test tracers use the same halo prediction and the same QUMOND prediction. The force samples use the original SPARC tabulation radii, matched to the velocity source angles within 0.012 kpc. [Observation crosswalk](../ngc7793_rotation_provenance_20261202/README.md) · [Dicaire et al., Table 3](https://arxiv.org/abs/0802.2545) · [Carignan & Puche, Table III](https://adsabs.harvard.edu/pdf/1990AJ....100..394C#page=5)

The force tables come from the compiled, uniform periodic 512³ lagRamses pilot with a 64 kpc box. The two force models share the stellar and atomic-gas mass model at a stellar M/L of 0.5. The Newtonian calculation adds an analytic NFW halo to the tabulated baryonic force. We search the previous halo grid up to $V_{200}=250$ km/s and repeat up to 500 km/s because the first optimum reaches the upper boundary. Both grids use the same spacing and $2\le c_{200}\le30$. We fit with the published diagonal velocity errors, then repeat after adding 6 km/s in quadrature, as in the earlier two-galaxy sensitivity analysis. [Per-radius inputs and outputs](summary.json)

| Prediction | Best-fit speed drop from 240″ to 420″ (km/s) | RMS against Hα (km/s) | RMS against H I (km/s) |
|---|---:|---:|---:|
| Fixed QUMOND | −1.19 | 10.89 | 8.77 |
| NFW up to 250 km/s, quoted errors | −13.41 | 18.14 | 14.83 |
| NFW up to 500 km/s, quoted errors | −15.23 | 19.51 | 16.10 |
| NFW up to 250 km/s, 6 km/s added error | −13.61 | 18.52 | 15.14 |
| NFW up to 500 km/s, 6 km/s added error | −15.57 | 20.13 | 16.64 |

The observed speed drops from 240″ to 420″ are **31.0 km/s in Hα** and **22.2 km/s in H I**. Negative drops indicate rising speeds. The fixed QUMOND curve has smaller RMS residuals than the best-inner-fit NFW curves for both tracers. Its nearly flat outer shape still misses the reported decline. In particular, the outer QUMOND speed at 420″ is 106.2 km/s, compared with 85.5 ± 14.7 km/s in Hα and 94.5 ± 4.6 km/s in H I. [Primary measurements and force comparison](../ngc7793_rotation_provenance_20261202/README.md)

The large best-fit halo speeds reflect degeneracy in extrapolating the inner rise. Over both grids and error prescriptions, every halo within an inner $\Delta\chi^2\le2.30$ predicts an endpoint rise. A wider cut of $\Delta\chi^2\le6.18$ admits some declining curves. The largest drop in this wider set is 5.74 km/s. These cuts define sensitivity sets on the tested grid. Their predictive coverage is unknown with radial covariance, deprojection errors, and uncertain baryonic profiles. The two observed endpoint differences and RMS comparisons are descriptive. The calculation uses a static spherical halo and a prescribed disc, with no halo response or galaxy evolution. The molecular-gas constraints still lack a complete radial map for this mass model. [Molecular-gas constraints](../ngc7793_molecular_inputs_20261202/README.md)

The adopted THINGS rotation curve declines on the shorter shared interval of 240″–390″. Published reanalyses of the same H I data show sensitivity to the assumed outer warp. [THINGS cross-check and projection sensitivity](../ngc7793_things_outer_20261203/README.md)

The [photometry-based comparison](../ngc7793_photometric_halo_20261203/README.md) uses the same compiled force pair, sets the NFW halo from two stellar mass estimates, and tests the Hα projection across the catalogue inclination range.

The [analysis](../../tools/ngc7793_outer_holdout.py) verifies the archived force table against the pilot manifest. Reproduce the [results](summary.json) from the lagRamses checkout.

```sh
python provenance/tools/ngc7793_outer_holdout.py \
    ../../reports/ngc7793_compiled512_nfw_holdout_1273169 NEW_SUMMARY.json
```
