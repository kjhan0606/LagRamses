# NGC 7793 rotation-independent NFW comparison

We use the Newtonian and QUMOND forces from the same compiled periodic \(512^3\) LagRamses run pair, with a 64 kpc box, stellar M/L = 0.5, and the prescribed atomic gas profile. We add a spherical uncontracted NFW halo to the Newtonian baryonic term in squared speed. The halo assignment uses photometry and population relations before comparing either model with a velocity. The two halo anchors vary the population-based halo estimate while keeping the stellar force fixed. [Compiled force and radial crosswalk](../ngc7793_outer_holdout_20261203/README.md)

The first anchor multiplies the SPARC luminosity \(7.05\times10^9\,L_\odot\) by the THINGS Kroupa M/L = 0.22 at 3.6 μm and divides the mass by 1.06 to put the estimate on the Chabrier scale. The second anchor uses the PHANGS Chabrier mass \(10^{9.36}\,M_\odot\), rescaled from 3.62 to 3.61 Mpc. The resulting stellar masses are \(1.46\times10^9\) and \(2.28\times10^9\,M_\odot\). Both enter the same Moster and Klypin prescriptions previously applied to NGC 2403. The nominal halo concentrations are 8.69 and 8.50. To measure sensitivity, we vary the forward stellar-mass relation by ±0.15 dex at fixed halo mass and the concentration by ±0.11 dex. The 18 combinations form a deterministic grid. [SPARC catalogue](https://astroweb.case.edu/SPARC/SPARC_Lelli2016c.mrt) · [THINGS Table 4](https://arxiv.org/html/0810.2100#S6.T4) · [PHANGS Tables 3–4 and Section 4.3](https://arxiv.org/html/2104.07739) · [IMF conversion, Eq. 2](https://doi.org/10.1088/0067-0049/214/2/15) · [Halo prescriptions](../ngc2403_external_halo_1324385/README.md)

## Outer velocities at the published geometry

The full outer interval includes the same five angles from 240″ to 420″ for Hα and Carignan–Puche H I. The THINGS comparison uses the four shared angles from 240″ to 390″. The mass column is the total-matter-equivalent halo mass within \(R_{200c}\). The speed drop is positive for a declining profile. All speeds, drops, and unweighted RMS residuals are in km/s.

| Model | Nominal halo mass (\(10^{11}\,M_\odot\)) | Drop to 420″ | Hα RMS to 420″ | H I RMS to 420″ | THINGS RMS to 390″ |
| --- | ---: | ---: | ---: | ---: | ---: |
| QUMOND | | −1.19 | 10.89 | 8.77 | 8.33 |
| NFW with THINGS M/L | 1.18 | +2.04 | 17.84 | 20.61 | 24.42 |
| NFW with PHANGS mass | 1.45 | +1.14 | 16.62 | 19.20 | 22.95 |

At the published geometry the smallest NFW RMS across the grid is 11.70 km/s for Hα, 12.86 km/s for Carignan–Puche H I, and 15.74 km/s for THINGS. QUMOND has smaller residuals at the same radii. The published Hα and Carignan–Puche H I curves drop by 31.0 and 22.2 km/s over the full interval. The largest NFW drop in the grid is 3.47 km/s. The photometry-based halo removes the sizable rise found when fitting the inner Hα speeds. Both predicted families leave a large discrepancy in the published outer slope. [Inner-fit reference](../ngc7793_outer_holdout_20261203/README.md) · [THINGS comparison and warp sensitivity](../ngc7793_things_outer_20261203/README.md)

## Radial inclination variation in Hα

We multiply the five published Hα speeds and marginal errors by sin 47° and hold the predicted circular speeds fixed. At each ring we invert the projected speed interval for the inclinations compatible with the model. The smallest peak-to-peak variation is the gap between the largest lower limit and the smallest upper limit, with zero for overlapping intervals. For a monotonically declining inclination, we also minimize the largest allowed gradient between rings. An independent constrained linear optimization reproduces the gradient bounds. [Per-ring bounds](halpha_warp_bounds.json) · [Analysis](../../tools/ngc7793_halpha_warp_bounds.py)

| Model | Minimum inclination span (degrees) | Minimum maximum decline (degrees/kpc) |
| --- | ---: | ---: |
| QUMOND | 5.94 | 1.89 |
| Baryons + NFW, THINGS stellar anchor | 5.54–7.67 | 1.76–2.44 |
| Baryons + NFW, PHANGS stellar anchor | 6.07–8.15 | 1.93–2.59 |

Every tested model allows a declining inclination consistent with all five marginal velocity intervals, and none allows a single inclination within all five intervals at the fixed force normalization. The Hα velocity errors allow overlapping required gradients for QUMOND and the THINGS-anchored NFW family. The bounds describe projection with fixed ring positions, position angle and mass distribution. An inference about the galaxy's warp would require fitting a velocity field and accounting for correlations between rings.

## Coherent Hα inclination sensitivity

We hold the inferred projected speed \(V_{\mathrm{H}\alpha}\sin47^\circ\) fixed at each of the five rings. Dividing by \(\sin i\) evaluates a coherent change from the SPARC inclination of \(47^\circ\pm9^\circ\). We use the same physical force radii and mass maps. The calculation measures sensitivity to velocity deprojection alone. A new tilted-ring fit would have to account for ring assignments, radial changes in orientation, and noncircular motion. [Dicaire et al., Table 3](https://arxiv.org/html/0802.2545) · [SPARC inclination](https://astroweb.case.edu/SPARC/SPARC_Lelli2016c.mrt)

| Model | Hα RMS at 38° (km/s) | Hα RMS at 47° (km/s) | Hα RMS at 56° (km/s) |
| --- | ---: | ---: | ---: |
| QUMOND | 20.41 | 10.89 | 17.80 |
| NFW with THINGS M/L | 36.30 | 17.84 | 8.73 |
| NFW with PHANGS mass | 34.82 | 16.62 | 8.60 |

At 56° the ordering reverses across all 18 NFW cases. The best RMS and the outer slope therefore probe different aspects of the curves. The Hα speed still drops by about 27.35 km/s at 56° because the coherent projection rescales every speed by the same factor. Uncertainty in the radial warp and the spatial distribution of molecular gas limits the shape comparison. The calculations use a spherical halo and a fixed disc. Predicting the profile of a live halo or performing formal model selection requires further evidence. [Molecular-gas inputs](../ngc7793_molecular_inputs_20261202/README.md) · [Grid and per-ring predictions](summary.json)

The [comparison script](../../tools/ngc7793_photometric_halo.py) reads the checksummed force table from Grammar job 1273169 and the archived observational crosswalk and THINGS comparison. Run it from the LagRamses checkout.

~~~sh
python provenance/tools/ngc7793_photometric_halo.py \
    /gpfs/kjhan/RAR_QUMOND/analysis/ngc7793_compiled512_nfw_holdout_1273169 \
    /home/kjhan/BackUP/rar/data/sparc/SPARC_Lelli2016c.mrt NEW_SUMMARY.json
~~~

## Grid and stellar mass sensitivity of the outer slope

The five matched radii from 240″ to 420″ give published speed drops of 31.0 km/s in Hα and 22.2 km/s in H I. The grid comparisons hold the same input stars and gas fixed at M/L = 0.5. The first two pairs use the independent periodic operator at a fixed 0.25 kpc cell width. The last pair uses the compiled periodic LagRamses grids at a fixed 64 kpc box side. We verified the stored checksums and matched the 64 kpc control and the compiled fine-grid velocities within a relative tolerance of \(10^{-13}\). [Per-ring differences and source hashes](force_sensitivity.json)

| Change | Largest speed difference over five rings (km/s) | Change in \(V_{240''}-V_{420''}\) (km/s) |
| --- | ---: | ---: |
| 32 to 64 kpc box | 1.76 | −1.33 |
| 64 to 128 kpc box | 0.19 | −0.14 |
| 0.25 to 0.125 kpc cells | 0.41 | +0.20 |

The last box-size and cell-size changes are small relative to the published drops. The box comparison at the finer cell width and the limiting isolated field remain unmeasured.

The archived 512³ field solutions span eleven discrete M/L values from 0.4 to 0.8. At each M/L, both gravity predictions use the same stellar normalization, the same atomic gas, and the same radial samples. Both nominal NFW haloes keep their photometry-based mass and concentration fixed when the stellar force changes. The M/L values are sensitivity cases, with no population weights. The 512³ reference at M/L = 0.5 reproduces the compiled force curves within the same numerical tolerance.

| M/L | QUMOND drop (km/s) | NFW drop with THINGS M/L anchor (km/s) | NFW drop with PHANGS mass anchor (km/s) |
| ---: | ---: | ---: | ---: |
| 0.40 | −2.50 | +0.19 | −0.70 |
| 0.50 | −1.19 | +2.04 | +1.14 |
| 0.60 | −0.05 | +3.73 | +2.85 |
| 0.70 | +0.98 | +5.31 | +4.43 |
| 0.80 | +1.93 | +6.78 | +5.91 |

At the published Hα inclination, the sampled cases up to M/L = 0.6 yield a smaller outer Hα RMS in QUMOND. At M/L = 0.7 and 0.8 both nominal NFW haloes give a smaller RMS. The largest predicted drop is 1.93 km/s in QUMOND and 6.78 km/s for the two nominal NFW haloes. These responses quantify the limited slope change in the tested stellar and atomic-gas profiles. The radial warp, molecular-gas distribution, and halo response still limit the interpretation of the observed drops. [Observed outer curves](../ngc7793_outer_holdout_20261203/README.md) · [Molecular-gas constraints](../ngc7793_molecular_inputs_20261202/README.md)

The [analysis](../../tools/ngc7793_outer_force_sensitivity.py) reads the completed small radial products for all seven control and M/L jobs and the compiled reference. The run names and file hashes are in [the result](force_sensitivity.json).

~~~sh
python provenance/tools/ngc7793_outer_force_sensitivity.py /gpfs/kjhan/RAR_QUMOND/analysis NEW_SUMMARY.json
~~~
