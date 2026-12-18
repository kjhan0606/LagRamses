# Gas motion at the registered l_PP position

The aperture is fixed at the registered site. We weight each leaf by
its mass times max(0,1-r^2/R^2)^3. The motion is relative to the weighted
centroid and bulk velocity. Rotation is the kinetic fraction projected
onto a best-fitting rigid rotation. The contraction fraction comes from
the orthogonal projection onto a velocity proportional to displacement.
It is unsigned. Positive inward_speed denotes inward peculiar motion.
The two fractions use peculiar kinetic energy. Any remainder can include
shear. The reported weighted mass differs from a spherical mass sum.

The gravity and pressure entries are moments in (km/s)^2, respectively
minus the mean dot product of displacement with peculiar gravity and
the mean dot product with thermal pressure acceleration. We checked the
pressure gradient against a discrete summation by parts and verified the
estimator with an analytic rotating and contracting flow. These moments
omit surface transport, evolution and cosmological terms in a full
virial analysis.

At a = 0.020007157295234 we use the flat matter plus Lambda expansion
rate of each input cosmology. We check the projected physical speed by
adding H times the displacement to each velocity and by subtracting H
times the weighted RMS radius from inward_speed. A negative value of
net_inward_speed means expansion in this projection. Speeds are in km/s.

| Model and job | R in cells | Inward peculiar | Hubble | Net outward |
|---|---:|---:|---:|---:|
| QUMOND 1776796 | 4 | 0.608 | 127.904 | 127.296 |
| QUMOND | 8 | 1.213 | 255.735 | 254.522 |
| QUMOND | 16 | 2.399 | 511.456 | 509.057 |
| LCDM 1776797 | 4 | 13.292 | 319.159 | 305.867 |
| LCDM | 8 | 8.412 | 639.788 | 631.376 |
| LCDM | 16 | 0.061 | 1289.287 | 1289.225 |

See ../peak_gas_support_1776797/summary.json for LCDM. We omit its gravity
moment because the saved potential predates the density update. The
apertures extend to 46.3, 92.6 and 185.3 physical kpc. The gas expands
on average in both parent runs. Smaller structures could still contract.
The two backgrounds and gas initial conditions differ. These projected
speeds cannot isolate a force law or provide a disc rotation curve.
