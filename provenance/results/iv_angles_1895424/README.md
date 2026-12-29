# Sensitivity of the angular response to the composite mesh

The dipole follows the imposed field more closely than the quadrupole
in all four versions of the fixed DDO 154 experiment. With the external
field at 45° to the pair of neighbours, the sine term contributes
2.44–2.54% of the squared dipole response across twelve rings. It
contributes 89.4–90.6% of the squared quadrupole response. The comparison
uses the changes relative to the same neighbours without an applied
field. The complete gravitational field also contains a strong
quadrupole from the neighbours themselves.

[125 pc figure](angles.pdf) · [All radii](response.csv) ·
[Angular projections](response.json) ·
[Checks](../iv_harmonics_1895392/summary.json) ·
[Original design and definitions](../iv_axis_1895342/README.md)

## Dipole at 7.64 kpc

The last three columns give the component along the applied field as a
percentage of the isolated QUMOND radial acceleration on the same mesh.
Angles measure the direction of the applied field relative to the
neighbours. Each row uses the same field strength for all directions.

| Grammar run | Cell (pc) | Box (kpc) | Refinement parameter (kpc) | Applied field / a₀ | 0° | 45° | 90° |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [1895342](../iv_axis_1895342/) | 250 | 256 | 8.5 | 0.003010 | 2.693 | 3.188 | 3.503 |
| [1895388](../iv_axis_1895388/) | 125 | 256 | 8.5 | 0.003010 | 2.753 | 3.234 | 3.537 |
| [1895389](../iv_axis_1895389/) | 250 | 256 | 10.5 | 0.003008 | 2.687 | 3.185 | 3.504 |
| [1895390](../iv_axis_1895390/) | 250 | 512 | 8.5 | 0.003038 | 2.715 | 3.213 | 3.532 |

The amplitude on each mesh comes from the central Newtonian acceleration
of the original single companion on that mesh. The box test also changes
this amplitude by about one per cent. The spread combines both effects.

Grammar 1895392 checked that reversal from 45° to 225° reverses the
odd moments while preserving the even moments of the polar gradients.
Rotating the applied field leaves the relative Newtonian forces unchanged
for the fixed mass distribution. Grammar 1895424 computed the coefficients
in coordinates aligned with the field. These tests do not establish
convergence for growing AMR structures or live discs.

## Consequence for a velocity measurement

The [single-companion projection](../iv_project_1895452/README.md)
shows that the signed second harmonic of the line-of-sight velocity also
contains a contribution from order three of the in-plane motion.
[Changing the viewing angle](../iv_projection_plot_1895500/sightline.pdf)
can reverse its sign even in an ideal cold disc. The
[FIRE-2 test](../iv_gasview_1895474/README.md) examines the separate
effect of gas motion and spatial coverage on measured rotation.
A cosmological test will need to predict the observed harmonics
jointly for the measured geometry of each host.
