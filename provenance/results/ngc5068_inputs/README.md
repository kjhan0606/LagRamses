# NGC 5068 before inspection of resolved velocities

## Selection

Start with the [16 registered positions](../mhongoose_centres/geometry.csv).
Remove the SPARC matches and past applications of the method. Three
remaining galaxies have a named S4G match in the earlier selection.
In [Table 3 of Veronese et al.](https://arxiv.org/html/2606.18104#S3),
the excluded sectors in NGC 1566 and NGC 1672 straddle the receding
major axis. NGC 5068 has a sector from 30 to 120 degrees in the sky
relative to the receding position angle, clear of both major axes
for apertures centred on the published origin. Use NGC 5068 as the
next application, retaining the existing failure decisions. Cross-check
catalogue aliases independently with a two arcminute search on
all 2352 S4G positions. The [IRSA TAP](https://irsa.ipac.caltech.edu/TAP/sync)
query uses SELECT object,ra,dec FROM s4gcat ORDER BY object with a
6000 row limit. Do not assume the profile mask
proves good kinematics in the retained regions.

## Geometry and measurements

[Healy et al. (2024), Table 1 and Section 4.2](https://amiga.iaa.csic.es/wp-content/uploads/2024/10/healy_et_al_2024.pdf)
distinguish an inner disc from an inclined outer H I component.
Use the tabulated inner orientation (inclination 35.7 degrees and
position angle 342.4 degrees) and optical centre at 13h18m54.5s,
−21d02m17s. Also use the fixed outer approximation of 53 and 224 degrees
and the ring centre at 13h18m56.31s, −21d02m41.8s from the registered
geometry. Retain the infrared P3 centre as a common reference in both.
Cross both orientations with all three centres, with no fitted shifts.
Each calculation flattens the entire source into one plane as a
sensitivity test. Neither represents the actual warp. Retain the
published 5.2 Mpc distance. Kinematic information enters the geometry.
Open no velocity map, channel cube, dispersion image, or rotation curve.

Use the [r00_t00 and r10_t00 deep maps](https://drive.google.com/drive/folders/1CkXjanR4pJf4AUoLboGV5rybBCyJ_tuM)
from [MHONGOOSE](https://mhongoose.astron.nl/Public-Data-Release.html).
Retain the target label, primary beam, and primary-beam-corrected
moment zero for each. Use the [S4G image, mask, and fixed ellipse](https://irsa.ipac.caltech.edu/data/SPITZER/S4G/galaxies/NGC5068.html)
with the [previous photometric convention](../eso_pair_public/README.md).
Keep all mass in both maps regardless of the azimuthal mask.
Include helium with factor 1.33, omit molecular gas, use stellar
M/L 0.5 and exponential heights 0.30 and 0.20 kpc for stars and gas.

Keep the original 11 opposing pairs, radii 8 to 200 arcsec in steps of
16 arcsec, and nine triplets with spacings of 32 arcsec. Test positive
H I support at both ends of each pair. Report the optimistic count
without the disturbance mask. Project the rays into sky coordinates
and compare each position with the published sector anchored at the
published ring centre with PA 224 degrees. Report both increasing and
decreasing angle conventions. Use the union of the exclusions for a
conservative count. Keep the centre, plane, and sign checks separate.
Do not substitute a passing subset of rays or positions.

## Gravity comparison

For every case solve the 3D Newtonian and QUMOND field equations
on 256 cubed and 512 cubed uniform periodic meshes in a 64 kpc box.
Use the stellar mass assigned NFW halo for the standard control.
Archive the signed differences between the model bends in acceleration
and the model rotation curves. Compare raw and centre-subtracted
accelerations. The original test requires positive inward baryon
accelerations and a maximum opposing log ratio at most 0.03 dex in
all choices on all three rings. Retain the 0.05 dex sensitivity check.
Report the lower bound allowing every positive constant stellar M/L
on each grid, with the same normalization across choices. Report
eligibility before considering any measured velocities. A failure
of the screen excludes a comparison with the current observable
and cannot favour either gravity law.
