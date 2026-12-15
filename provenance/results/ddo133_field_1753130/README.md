# DDO 133 static gravity fields

Grammar array 1753130 completed at revision
[13a4227](https://github.com/kjhan0606/LagRamses/tree/13a4227397783dd4c24cf2fff828ab909937ca9c).
The [mass maps and comparison definitions](../ddo133_maps_1753106/README.md)
fix the choices before the field calculation.

| Task | Origin | Position angle | Node | Elapsed |
| --- | --- | --- | --- | --- |
| 0 | P3 | 0° | grammar007 | 217 s |
| 1 | P3 | 20° | grammar034 | 219 s |
| 2 | Iorio | 0° | grammar034 | 219 s |
| 3 | Iorio | 20° | grammar007 | 217 s |

The 48 combinations use three uniform meshes, two stellar profiles,
two H I maps, two centres, and two position angles. The base grid has
256 cells per side in 32 kpc. The fine grid has 512 cells per side in
32 kpc. The wide grid has 512 cells per side in 64 kpc.

Each task verified the integrated mass, the sky-plane array order,
the density against a reading of the lagRamses disc map format,
and the invariance of azimuthal means to subtraction of a uniform
acceleration. The gravity solver uses the periodic discrete reference
operator. No compiled lagRamses evolution or AMR interface is tested.

The products directory under each task contains physical masses
and the nominal halo parameters in parameters.csv. The file curves.csv
reports signed mean and median inward forces, inward counts out of
64 azimuths, and speed proxies from positive medians in each frame.
The compressed fields.npz retains the force samples in metres per
second squared. Keys combine light, gas, mesh, and field. For g
(Newtonian baryons) and q (QUMOND), the axes are frame, component,
radius, and angle. Frames are original and centre subtracted.
Components are inward and tangential. Centre keys give Cartesian
accelerations. No measured velocities or snapshots were used.
