# WALLABY DR2 high-resolution integrated H I intensity inputs

The files.csv register covers all 22 morphological candidates
from the [catalogue-only screen](../rar_wallaby_dr2_screen_1765059).
The [retrieval script](../../tools/rar_wallaby_mom0_fetch.py) uses
CADC ObsCore to select each high-resolution source-data plane and
follows the public DataLink record ending in _mom0.fits. The 22
files total 2,580,480 bytes. The register pins the source URLs,
file sizes and SHA-256 checksums. The FITS files are stored in the
project data/wallaby/dr2_mom0 directory. No spectra, velocity maps or
cubes were downloaded.

The geometry check uses actual major axis, minor axis and angle of
the beam. It transforms the Gaussian beam covariance to the plane
defined by the H I intensity ellipse and tests the radial width
along each of the 11 ray pairs. It uses both the H I catalogue
centroid and S4G position, with a finite sensitivity set of
axis-ratio shifts \(0,\pm0.05\) and position-angle shifts
\(0,\pm5^\circ\). For each ray, positive emission in the largest
flux-weighted connected component is required at 40, 72 and
104 arcsec. The strongest geometric flag requires at least
two directional beam widths between the three radii in every
scenario. This flag measures geometry, without establishing the
inclination, halo, orbital, or velocity model.

## Common angular support for force and velocity estimators

A separate design asks whether one common angular mask can define
a rotation statistic when H I gaps prevent full coverage. The
mask intersects covered opposing-ray pairs over the three radii
and all 18 source geometry scenarios. Remove both azimuths
reflected across the major axis if either fails the intersection.
The same mask and uniform azimuth weights enter all three radii,
both sides, and the model and observed estimators. This preserves
angular parity for circular projections and cancels the
odd-in-azimuth part of a radial-flow projection under ideal
symmetric sampling.

The feasibility threshold is at least seven of the eleven original
opposing-ray pairs including the major axis. Retain the original
two-beam requirement at every geometry, evaluated over all rays.
The threshold preserves more than half the declared angles and
the best projected rotation leverage. Seven aperture rays do
not imply seven independent measurements. The common mask still
requires mock velocity recovery, a covariance estimate, and an
independently evaluated prediction gap. No speed data enter the
mask definition or the geometry screen.
