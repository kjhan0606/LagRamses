# ESO 444-G084 atomic hydrogen from the MHONGOOSE release

We obtained the primary-beam-corrected moment-zero maps, projected detection masks, and primary beam maps for J1337-28 in the MHONGOOSE Deep Data Release 1. The original FITS files and the release README are stored under `/home/kjhan/BackUP/rar/data/mhongoose/eso444-g084/`. The archived measurement report identifies the six FITS files by SHA-256. The projected mask matches the nonzero finite intensity footprint pixel for pixel in both configurations. The minimum primary-beam response across either source footprint is at least 0.9898. [Public survey release](https://mhongoose.astron.nl/Public-Data-Release.html) · [J1337-28 original maps](https://drive.google.com/drive/folders/13e04nh4PWZD_iScysCPCTVy3q_q00B0r) · [Input hashes](summary.json)

We integrate the signed intensity over the published mask using the FITS pixel and restoring-beam areas and convert m/s to km/s. The optically thin mass conversion is `M_HI/M_sun = 235600 D_Mpc^2 F_Jy_km/s`. The adopted distance is 4.60 Mpc. The restored intensities give hydrogen masses before applying a helium correction.

| Configuration | Beam FWHM (arcsec) | Signed flux (Jy km/s) | Detected H I mass (10⁸ solar masses) |
| --- | --- | ---: | ---: |
| `r00_t00` | 8.03 × 7.38 | 20.185 | 1.0063 |
| `r10_t00` | 25.70 × 18.53 | 21.255 | 1.0596 |

The fluxes agree within about 1.3% with the near-matching 20.2 and 21.0 Jy km/s measurements in Namumba et al. Table 3. The two release maps differ in integrated flux by 5.3% relative to the finer map. Clipping negative retained pixels changes either total by less than 0.012%. Resolution, weighting, and the resulting masks can affect both the flux and where it is recovered. [Namumba et al., Table 3](https://arxiv.org/html/2506.04101v1#S4.T3)

## Radial sensitivity

We use 15″ annuli through 330″, roughly 7.36 kpc at this distance. Each mass sums detected pixels in the sky projection of the annulus. Dividing by the full face-on annulus area gives the detected mass contribution to the mean surface density. The output separately records the fractional projected area of the detected footprint. Pixels outside it may contain undetected emission. Adjacent annuli share a restoring beam, especially in the coarser map.

The Namumba case uses the kinematic center in their Table 7 and mean inclination and PA of 49° and 90°. The Veronese case uses their Table 2 center and 47° and 70°. The case labels specify fixed geometry applied to the same moment maps. The profiles do not reproduce the source papers' radial warp fit or spectral stacking. [Namumba et al., Table 7](https://arxiv.org/html/2506.04101v1#S5.T7) · [Veronese et al., Table 2](https://arxiv.org/html/2606.18104v1)

| SPARC feature radius at 4.60 Mpc (kpc) | Enclosed detected H I mass over both maps and geometries (10⁷ solar masses) |
| ---: | ---: |
| 1.229 | 3.59–4.19 |
| 2.210 | 7.20–7.85 |
| 4.229 | 9.98–10.41 |

At 2.210 kpc, changing the fixed geometry at the same resolution lowers the enclosed H I mass by about 8% from the Namumba case. At the outer feature radius, the 180″–195″ annulus contains detected emission over 21–29% of its projected area in the finer map and 72–75% in the coarser one. The differences in this annulus survive a negligible change from clipping negative pixels. This motivates retaining both weightings and constraining the warp before constructing one adopted gas source.

These maps provide a gas profile through the outer SPARC feature radius. The [MeerKAT circular-speed table](../sparc_baryon_feature_screen_20261203/namumba2025_table5.csv) ends at 3.87 kpc. A comparison over the full feature still requires a circular-speed estimate at 4.229 kpc with a compatible projection. The stellar component is also needed for a matched force solve.

```sh
python provenance/tools/eso444_mhongoose_hi.py /path/to/eso444-g084 NEW_OUTPUT
```

[Annular data](annuli.csv) · [Flux and geometry results](summary.json)

The [matched fixed-source inputs](../eso444_fixed_source_inputs_20261203/README.md) now combine these gas profiles with the SPARC stellar geometry and two independently specified stellar masses at the same distance.
