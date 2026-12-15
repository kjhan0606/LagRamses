# MHONGOOSE follow-up before any velocity inspection

Use [Tables 1, 2, and 3 of Veronese et al.](https://arxiv.org/html/2606.18104#S3)
for the 16 survey positions, distances, ring geometry, and sector flags.
The [survey configuration table](https://arxiv.org/html/2404.01774#S4)
gives 7 arcsec pixels for the untapered robust 1.5 product.
The orientation and dynamical centre estimates incorporate external kinematic
information. Do not open velocity images, spectra, or observed rotation curves.
Use [IRSA TAP](https://irsa.ipac.caltech.edu/TAP/sync) with the query

```sql
select object,ra,dec,sky1,ssky1,esky1,mag1,sma1_25p5,pa1_25p5,ellip1_25p5 from s4gcat where object in ('ESO349-031','ESO473-024','NGC0289','ESO300-014','ESO300-016','NGC1371','ESO302-014','NGC1566','NGC1672','NGC1744','KKS2000-23','UGCA307','NGC5068','ESO444-084','NGC7424','NGC7793')
```

The named matches do not test catalogue aliases. Cross-check positions
against 175 SPARC entries within two arcminutes, retaining the nearest
neighbour distance. Prefer galaxies with a named S4G entry, no SPARC
overlap, and no excluded sectors in the published H I profile.
NGC 1744 is a development case. NGC 7424 is a candidate for the same
blind source screen. A small inclination limits velocity inference.

## Decision for NGC 7424

Use the [deep maps](https://drive.google.com/drive/folders/1h_6e3-oQPVUUFyXi4rWfyghRInHn8Hvf)
and [S4G photometry](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC7424.html).
The primary origins are two fixed positions, the published ring centre
and the centre of the P3 fixed ellipse. No displacement or optimized
centre is allowed. Keep the sky registration between stars and gas.
Adopt 7.9 Mpc, inclination 26 degrees, and position angle 226 degrees.
Use the [two ESO galaxies' source conventions](../eso_pair_public/README.md),
including stellar M/L of 0.5, a 239.8 arcsec stellar semimajor axis,
a 1.33 gas correction, exponential heights of 0.30 and 0.20 kpc, and
64 kpc periodic box. Use r00_t00 and r10_t00 independently. The r15_t00
map provides astrometry only.

Keep 13 angular radii from 8 through 200 arcsec in steps of 16 arcsec,
triplets 32 arcsec apart and 11 antipodal pairs from −28.125 through
28.125 degrees about the major axis at steps of 5.625 degrees. Require
positive H I at all nearest pixels. Require positive inward Newtonian
baryonic accelerations before and after origin subtraction in both
reductions and at both origins. Each triplet must satisfy the maximum
pair mismatch of 0.03 dex everywhere. Report 0.05 dex separately.
Archive the 256 cubed QUMOND field predictions and the spherical
luminosity-assigned NFW comparison even on a failed selection. Test all
positive constant stellar M/L and the restricted 0.3 to 0.7 interval.
Repeat the linear test at the photometric centre on a 512 cubed mesh.
Neither a favourable origin alone nor a rescaled mass can rescue
a failed primary screen. A pass would still require projected mock
observations, control of nuisance parameters, and independent validation.

## Frame sensitivity

Following the December Astra 6.3 review, test the ESO sources and
NGC 7424 at fixed infrared origins allowing arbitrary uniform
acceleration in the reference frame. Keep the maxima, thresholds,
coverage, and radii fixed. First allow independent offsets per angle
and map, common across the three radii. Test a single Cartesian vector
per map where the relaxed conditions permit a solution. A frame
adjustment does not move the origin or model the QUMOND external
field effect. A failure concerns feasibility of the selected contrast
and cannot by itself distinguish gravity models.
