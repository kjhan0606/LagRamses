# Which part of the vertical force changes under mesh refinement?

Grammar job 1894922 takes the [weak-field gas and stars](../iv_equilibrium_1894890/)
in a 20 kpc periodic domain. We divide each original 128³ cell into
equal subcells at its original density. The result tests the force
operator at fixed mass distribution. Finer meshes contain no new
information about the galaxy. Ring membership follows parent cells.
No hydro steps or relaxation enter this comparison.

We solve QUMOND twice on each mesh, with a perpendicular Newtonian
field of 0.003 and 0.03 a₀. The uniform acceleration itself is absent
from the internal field. We difference the strong and weak solutions
before comparing meshes. Each entry is a mass-weighted vertical
acceleration difference in units of a₀.

| Mesh | All baryons | Gas | Stars | Gas minus stars |
| ---: | ---: | ---: | ---: | ---: |
| 128³ | −0.0008584 | −0.003133 | +0.02680 | −0.02993 |
| 256³ | −0.0001411 | −0.002705 | +0.03103 | −0.03373 |
| 512³ | −0.0000365 | −0.002622 | +0.03140 | −0.03402 |

The net acceleration of all baryons approaches zero as the cell
width decreases. The difference between the components persists.
The Newtonian field of the baryons alone gives a mass-weighted mean
below 1e−12 a₀. In both QUMOND calculations, weighting the Newtonian
field by minus the phantom density reproduces the net internal force
on the baryons within 1e−12 a₀ after division by total baryonic mass.
This reciprocity check tests the periodic discrete convolution. It
does not enforce exact momentum conservation of QUMOND on the mesh.

For the gas in the seven rings, the relative L2 change in the radial
response falls from 0.552% between 128³ and 256³ to 0.151% between
256³ and 512³. The corresponding vertical changes are 4.42% and
0.871%. The finer result sets the denominator. In the finest solve,
the mean stellar acceleration change is larger than the mean gas
change in magnitude. Fixing the stellar potential therefore omits
a response that matters when interpreting the gas displacement.
A live stellar disc is needed to follow their relative motion.

[All components](forces.csv) · [Differences and norms](summary.json) ·
[Box-size experiment](../iv_box_1894916/README.md)
