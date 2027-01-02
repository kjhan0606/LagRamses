# Which changes reverse the median radial peculiar acceleration in G451?

We used the [same centres and plane normals](../../g451_plane_scan_1924027/measured/)
in each of five gravity solutions on the whole periodic volume. Job 1924148
passed the [tests](validation.txt) and the earlier single-plane comparisons.
The [fractions](fractions.csv) measure solid angle on one hemisphere. The
two spin directions carry zero weight.

## At the ΛCDM peak

At 8, 12 and 16 proper kpc the median points inward for ΛCDM gas under
both laws. Adding CDM to the Newtonian source preserves the sign.
Substituting the gas distribution from the QUMOND zoom gives an outward
median under either law. The pattern holds for every sampled orientation
at redshifts 48.98 and 39. Both meshes, all three azimuth samples and
the two quadrature rules give the same signs. The two full models agree
in sign with the corresponding native fields in every sampled plane.

## At the QUMOND peak

At 8 proper kpc a change in law at fixed QUMOND gas can reverse the
median from outward to inward. The table reports percentages of the full
hemisphere. The last column requires both signs to persist across both
meshes and all azimuth samples. We do not rescale by the fraction of
planes passing the stability test.

| Redshift | Normals | 256³ | 512³ | Stable reversal |
| --- | ---: | ---: | ---: | ---: |
| 48.98 | 144 | 6.10 | 6.10 | 4.09 |
| 48.98 | 576 | 5.20 | 5.20 | 4.69 |
| 39 | 144 | 6.10 | 5.13 | 2.01 |
| 39 | 576 | 4.62 | 4.62 | 4.10 |

The two quadratures differ at the percentage point level. For example,
the stable fraction at redshift 39 doubles between the two quadratures.
A single plane can miss a sign change. The present sampling does not
determine a precise angular boundary.

The comparison isolates the instantaneous response at fixed sources.
The experiments do not measure galaxy frequencies or circular speeds.
The [homogeneous contribution](../../g451_plane_gravity_1924131/) keeps
the median relative gravity inward in both native zooms.

## Reproduction

Run `sha256sum --strict -c artifacts.sha256` here. From the parent
directory run `python3 -IsB verify.py | cmp - measured/fractions.csv`
with NumPy available. Each `medians.npz` stores SI accelerations along
axes for mesh, centre, field, radius, normal and azimuth set. See the
[method](../README.md) for the individual fields. Values in the
[earlier epoch](step621/fractions.json) and [later epoch](z39/fractions.json)
give all quadrature results and Poisson residuals.
