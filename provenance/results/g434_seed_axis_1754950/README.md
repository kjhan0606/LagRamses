# Dependence of the black hole site cut on the grid axes

Grammar 1754950 used revision 373af9442bb91674cd4795b7c4c11db0f79996db.
The [generator](../../tools/g434_seed_axis.py) reuses the
[compiled selection fixture](../g434_seed_kernel_1754926/README.md)
and the unchanged kjhan_quenching routine. Six equal masses form three
opposite velocity pairs along orthogonal axes. Each speed is √3 times
the corresponding principal dispersion. The total mass, zero mean and
kinetic energy are fixed during each sweep. Grid stellar density passes
the 0.1 cut throughout.

For axial dispersion A, transverse dispersions B and symmetry axis u,
the variance along Cartesian coordinate i is

    Cii = B² + (A² − B²) ui².

The routine admits a grid if max(Cii) > 400 (km/s)². For A > 20 > B,
this requires max |ui| > t with t = √[(400 − B²)/(A² − B²)].
For t ≥ 1/√2 the six polar caps do not overlap in area. Their combined
fraction is 3(1 − t) because each direction cosine is uniform on [−1,1].
The compiled test checks that fraction to 0.001 where applicable and
compares every flag against the tensor formula for all eight tensors.

In [cases.txt](cases.txt) the first two columns are A and B in km/s.
The next two show acceptance for an axis and a body diagonal. The last
three report passing directions, total directions and their ratio on a
100000-point Fibonacci sphere, excluding the two explicit controls.
These deterministic fractions are geometric, with no sampling errors
from a galaxy population assumed.

All 800000 directions and 16 controls agreed with the tensor prediction.
Isotropic dispersions of 19 and 21 km/s gave zero and full acceptance.
All six anisotropic cases passed along the axis and failed along the
diagonal. With A = 24 and B = 12 km/s the accepted fraction was 0.69069,
compared with 0.69060 from the cap areas. With A = 21 and B = 12 it
fell to 0.21475.

For the matched gravity runs, retain the velocity covariance of candidate
grids before this cut. Its largest eigenvalue bounds the maximum over
orientations, and its trace divided by three bounds the minimum from
below. A largest eigenvalue at most 400 excludes every orientation.
A mean eigenvalue above 400 admits every orientation. Count intermediate
cases separately to identify susceptibility before interpreting shifts in
the central force. This diagnostic leaves the production criterion intact.

Only the stellar site test is evaluated here. Neither actual BH formation
nor a change to an observed RAR residual follows from this experiment.
The input manifest names staged files at the pinned revision. Check the
archive with sha256sum -c results.sha256.
