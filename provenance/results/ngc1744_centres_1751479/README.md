# NGC 1744 gravity fields before velocity access

Grammar 1751479 completed on grammar068 in 48 s. The step recorded
1,974,544 KiB peak RSS. The [runner](../../tools/ngc1744_centres.sbatch)
used revision 5c50e340811cc9a6f196c3ab52d4a3608aebf4fe with
[stellar reconstruction 1751170](../ngc1744_light_1751170/README.md)
and [gas registration 1751472](../ngc1744_disc_1751472/README.md).
The source maps use nominal sky, harmonic fill, stellar M/L 0.5,
gas mass 1.33 times the H I mass, and exponential heights of
0.30 kpc for stars and 0.20 kpc for gas. The gas origin stays fixed.

The [four reconstructions](../../ngc1744_photometric_centres.md) isolate
translation, reconstruction at fixed stellar mass, and normalization.
The [mass table](products/budgets.csv) reports the same gas mass for
all cases. Cases A, B, and C share one stellar mass and halo. Case D
uses the H I centred stellar normalization and a new halo assignment.
For each reconstruction the periodic reference solver uses a 64 kpc
box with 256³ cells. Both the resolved and the azimuthally averaged
stellar maps receive separate Newtonian and QUMOND field solutions.
The NFW control adds a spherical halo to the Newtonian baryon force.

The [beam comparison](products/beam_changes.csv) uses cold circular
speeds on the projected H I map. Any positive beam weight from an
emitter without valid circular support invalidates the corresponding
centroid. We retain missing values. All four cases give a complete
smoothed velocity contrast on three of nine triplets with resolved
light, centred at 6.13, 6.85, and 7.57 kpc. The circular stellar maps
also retain 4.69 and 5.41 kpc. The [ray table](products/ray_matching.csv)
records no common 0.05 dex baryon match even before testing the sky.
Projection completeness and baryon matching impose separate conditions.

The full manifest passed in the run directory. Run
`sha256sum -c --ignore-missing artifacts.sha256` here for the archive.
Packed mass maps and midplanes remain on Grammar. No observed velocities,
AMR evolution, or volume snapshots entered the job.
