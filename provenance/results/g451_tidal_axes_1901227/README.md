# Does the external field point along the stretching axis at G451?

At [redshift 48.982](../g451_pair_update_1890162/) the angle between
the external Newtonian field and the principal stretching axis is
30.69° for gas and cold dark matter in ΛCDM and 76.28° for gas in
the baryon-only QUMOND run. The two directions can therefore be
distinguished geometrically in this region. Whether they can be
distinguished in a velocity map requires an evolved disc.

[Figure](angles.pdf) · [Angles for all sites](axes.csv) ·
[New tidal tensors](lcdm_tides.csv) · [Poisson checks](checks.csv)

![Field direction relative to the tidal stretching axis at G451](angles.png)

## How the directions were measured

The field and the axis in each angle come from the same simulation
and the same matter components. We average the exterior Newtonian
acceleration over 257 parent cells within four grid spacings of G451.
We fit a linear gradient over those same cells. Its symmetric traceless
part T describes the shear. We take the acute angle between the mean
acceleration and the eigenvector of T with the largest eigenvalue.
The sign of an eigenvector is arbitrary.

The field need not point toward any principal axis. At the last epoch
the **nearest** axis in QUMOND is the intermediate one, 41.49° away.
In ΛCDM the nearest axis is the stretching axis. The 19.65° in the
[environment table](../g451_envnext_1895029/paired.csv) compares the
two gas fields **between models**. It answers a different question.

| Redshift | ΛCDM gas | ΛCDM gas and CDM | QUMOND gas |
| ---: | ---: | ---: | ---: |
| 84.47 | 28.80° | 29.90° | 71.70° |
| 71.08 | 29.06° | 30.12° | 75.23° |
| 58.83 | 29.43° | 30.38° | 76.07° |
| 48.98 | 29.87° | 30.69° | 76.28° |

The table excludes sources within eight parent cells. This cut and
the aperture are fixed in comoving units. At the fourth epoch the
aperture radius is 11.58 proper kpc. Excluding sources within 11.58,
23.16 or 46.32 proper kpc gives 27.73°–30.69° for total matter in
ΛCDM and 76.28°–76.59° for QUMOND gas. The ranges measure sensitivity
to a boundary choice. They cannot estimate statistical uncertainty.

## Numerical checks and scope

[Grammar 1901227](job.sbatch) read the latest ΛCDM checkpoint and
reused the [seven earlier tensor measurements](../g451_tides_1895266/)
including the QUMOND output at redshift 48.982. The calculation
reproduced the 63 field measurements at this epoch across seven sites,
three exclusions and three choices of source. The [analysis](../../tools/g451_tidal_axes.py)
tests a known tensor, rotates the coordinate system, reverses the field
and rejects repeated eigenvalues. It checks the direction cosines
against those from the original gradient fit. The output includes both
adjacent eigenvalue gaps divided by the Frobenius norm of T. For a
unit field vector u, transverse_norm is the magnitude of the cross
product of u and T u divided by the same norm.

These are three-dimensional quantities on the 256³ parent mesh.
Only the Newtonian source field enters the QUMOND column. The
calculation does not split the nonlinear acceleration into separate
internal and external terms. The initial gas fields, expansion
histories and matter contents differ. At this epoch no ring shows
[rotational support](../g451_circulation_1895565/). These measurements
cannot establish a gravity signal in an H I disc, and the different
sites and times share one set of initial phases.

Run `sha256sum --strict -c artifacts.sha256` to check this archive.
The batch file stages its small inputs from the [recorded revision](revision.txt).
