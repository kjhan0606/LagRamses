# Where the early gas density peaks coincide in the G451 box

Do common primordial phases bring the densest gas to the same position
before either model forms galaxies? Compare the two initial gas fields at
redshift 99 and the two existing outputs at redshift 58.832. These are the
initial and latest common epochs at the time of this design. Use the entire
periodic volume instead of selecting a neighbourhood around a known peak.

## Define both catalogues independently

Use the [same estimator](results/g451_box_expansion_1885302/) for gas
density relative to the cosmic mean and for D, the instantaneous expansion
rate of the gas relative to the background in each model. At every centre
on the 256³ grid, average over a sphere of radius four grid intervals
(0.390625 comoving Mpc/h). Select the centres with density above the
cosmic mean and D below one. Report their volume fractions and how the
two selections change at fixed coordinates between epochs. Separately,
record D in both models at every centre in a joint histogram. No
overlapping aperture counts as an independent trial.

Select a peak if its mean density exceeds the mean density at every other
centre within the same radius, the density exceeds the cosmic mean, and D
is below one. Exclude ties. Apply the density maximum test before the
kinematic cut. These peaks need not contract. Only D below zero indicates
instantaneous contraction on the chosen scale. Report the number satisfying
this stronger test.

## Compare positions and preserve spatial correlations

Connect two peaks in different models when the minimum periodic distance
between their centres is at most one aperture radius. For each direction
count sources with no, one, or multiple neighbours. An isolated pair has
one neighbour on each side. Test matching distances of half and twice
the aperture radius. Repeat the entire selection with radii of two and
eight grid intervals. Changing the radius changes the physical scale
and does not test convergence with mesh resolution.

For the primary matching distance at each radius, translate one whole
catalogue by every possible integer displacement in the box. At each
displacement, count how many source peaks lie within the radius of at
least one target peak. A periodic cross-correlation of the source points
with the union of target spheres yields these counts. Its mean equals
the source count times the target covering fraction. Check this identity
and compare selected displacements with direct counts. These shifts preserve
internal correlations and break the registration of the primordial
phases. They provide a reference distribution. The displacements do not generate
independent universes or test the significance of a theory of gravity.

The two calculations differ in their transfer functions, expansion
histories, matter content and gravity. A common base grid does not
equalize the earlier refinement histories. Positions alone cannot
identify shared fluid elements, haloes, or galaxy counterparts. In
particular, a large disparity in peak counts can limit associations in
one direction even when every peak in the smaller catalogue has a
neighbour. Report both denominators.

[Analysis](tools/g451_gas_peaks.py) · [Grammar script](tools/g451_gas_peaks.sbatch)
