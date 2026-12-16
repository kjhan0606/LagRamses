# Stellar geometry check for NGC 2541 and NGC 4414

Grammar 1762155 at 9f8a737d uses the [restricted IRSA S4G table and access disclosure](../hgphot_inputs/README.md) and [HALOGAS DR1 maps](../halogas_inputs/README.md). This research made use of data from WSRT HALOGAS-DR1. No kinematic values enter. The four isophotes (3.6 and 4.5 microns at 25.5 and 26.5 AB mag per square arcsec) are correlated measurements from a tracer independent of H I. They are not four independent observations of gravity.

The [calculation](../../tools/hgphot.py) sets the projected stellar axis ratio to 1 minus ellipticity. With assumed intrinsic short-to-long axis ratio t of zero or 0.2, take the cosine of inclination from the oblate relation q² = [(b/a)² − t²]/(1 − t²). Recompute the H I 95 percent radius and opposing ray coverage at fixed S4G centre under each stellar geometry. Use each tabulated semi-major axis as a proxy for the extent of measured light. This does not establish usable light at every ray, especially in the thick case.

[Cases](cases.csv) report the ellipse width and conservative beam bound separately. In the [summary](summary.csv), ellipse and bound count isophotes meeting 32 arcsec, common counts triples supported across the four geometries and within lists the common middle radii with the outer ring inside each corresponding isophotal semi-major axis. Support is assessed separately from resolution.

The projected ellipse remains within 32 arcsec across both thicknesses and all four isophotes for both galaxies. NGC 4414 spans 26.71–28.42 arcsec and retains middle radii 72, 88 and 104 arcsec within the light proxy. NGC 2541 spans 26.33–31.87 arcsec and retains 72 and 88 arcsec. All triples have 32 arcsec spacing. The nominal conservative bound passes only one thin NGC 4414 case and none for NGC 2541. Neither qualifies under a robust conservative rule. The geometry choices were made after exploratory inspection of the H I morphology.

Prioritize NGC 4414 for a masked stellar map check because of its wider margin and additional common triple. Keep the fixed selection and the exploratory alternative distinct. A match in angular resolution cannot certify equal baryonic acceleration, beam independence or model discrimination.

Verify with `sha256sum -c artifacts.sha256`.
