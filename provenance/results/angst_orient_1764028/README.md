# Eight deprojections on the 384³ grid

Grammar 1764028 completed in 6 minutes 2 seconds at 4 arcsec spacing. The [coarser run](../angst_orient_1764027/README.md) uses the same box with 8 arcsec cells.

The [calculation](../../tools/angst_orient.py) at 4e92273e combines four S4G isophotes with two intrinsic flattenings for each of DDO 99 and DDO 190. For each geometry it deprojects the full natural H I map and reconstructs the stellar source at M/L = 0.5 and 0.7. The intrinsic flattening enters the inclination estimate. The exponential scale heights stay fixed at 100 pc for gas and 200 pc for stars. The assumed background stays at its nominal value. Observed kinematics remain sealed.

The [ring table](fields.csv) uses [the original field conventions](../angst_field_1763985/README.md), with iso and thickness added. The [array](rays.npz) uses keys formed by prepending those two fields to the original keys. The driver requires all 32 arrays and checks every 1_25p5, thickness 0.2 radial acceleration against the corresponding original solution. Stellar aperture masses and full gas masses are checked again. These geometries reuse images and are correlated.

Verify retained artifacts with `sha256sum -c artifacts.sha256`.
