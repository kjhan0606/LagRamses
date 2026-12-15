# Two external RAR candidates, first pass without measured velocities

The earlier sample register lists ESO 300-G014 and ESO 302-G014 outside
SPARC. Neither galaxy counts as confirmation from an independent test.
Use only the intensity maps and sky geometry for selection. Keep measured
velocity fields, rotation curves, and cubes closed.

## Data and conventions

[MHONGOOSE](https://mhongoose.astron.nl/Public-Data-Release.html)
provides the r00_t00 and r10_t00 primary-beam-corrected H I integrals,
projected source labels, and primary beams. The file IDs in hi.csv refer to
[ESO 300-G014](https://drive.google.com/drive/folders/1pijlDK1kJ7ietvyrx83TyR9E_1-E0G96)
and [ESO 302-G014](https://drive.google.com/drive/folders/1ozTgxYQhsX8HS-_Vr-3LioFZGJkuwV8B).
The input manifest also covers S4G P1, P2, and P3 products for
[ESO300-014](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/ESO300-014.html)
and [ESO302-014](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/ESO302-014.html).
The [IRSA TAP](https://irsa.ipac.caltech.edu/TAP/sync) catalogue query was

```sql
select object,ra,dec,sky1,ssky1,esky1,mag1,sma1_25p5,pa1_25p5,ellip1_25p5 from s4gcat where object in ('ESO300-014','ESO302-014')
```

Use 10.9 and 16.8 Mpc from [de Blok et al. 2024, Table 1](https://arxiv.org/html/2404.01774#S2.T1).
Adopt the published dynamical origins, inclinations, and position angles in
[Veronese et al. 2026, Table 2](https://arxiv.org/html/2606.18104#S3).
Repeat around the infrared centre without shifting the stars relative to the gas.
The published geometry carries kinematic information. Table 3 excludes
sectors of 210 to 300 degrees and 120 to 180 degrees, respectively, for
the H I profile analysis. Keep the full target mass in the force calculation.
The map footprint provides an optimistic screen before any sector veto.

## Decision before field calculation

Fix the NGC 1744 angles and 13 radii from 8 to 200 arcsec.
All three rings of a triplet with 32 arcsec spacing must show positive H I
at the nearest pixel along both members of all 11 pairs. Record support
separately for each radio map and origin. Check the maximum opposing
difference in log baryon acceleration at 0.03 dex and report 0.05 dex as
a sensitivity test. Require inward forces in both frames. Never substitute
a favourable subset of angles or inspect observed velocities after failure.

The stellar aperture ends at the S4G 25.5 mag per square arcsec semimajor axis.
Use the fixed P3 ellipse, the P1 mosaic on the linear tangent plane, the P2 mask,
and the catalogue sky. Fill missing pixels with the unmasked mean in 2 arcsec
elliptical annuli. Normalize the resolved light to the P3 corrected aperture
flux at a stellar mass-to-light ratio of 0.5 in solar units. The aperture
omits outer light. Balance the gas flux in 16 arcsec disc annuli. Merge
negative annuli inward, or outward at the centre, before rescaling positive
pixels to conserve the signed sum per merged annulus in each component.
The gas includes a helium factor of 1.33. No molecular component enters.
