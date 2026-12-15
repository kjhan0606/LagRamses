# DDO 52 sector contrasts on four periodic grids

Grammar 1751256 completed on grammar014 in 342 s with one CPU.
The peak step RSS reached 16,459,844 KiB. The job used revision
6f4944668ce9b62d64dc665b6c757c01b85c21c5 and the --projection mode
of [ddo52_force_resolution.sbatch](../../tools/ddo52_force_resolution.sbatch).
No snapshot or evolution output was written.

The [sector table](projection_margins.csv) compares the periodic QUMOND
prediction with the local vector boost at 36, 72, and 108 arcsec.
Both H I reductions give a negative difference on the positive end of
the major axis and a positive difference on the opposite end for every
grid. The 256³ reference at 64 kpc passed the check against the compiled
lagRamses results from Grammar 1746290. The other grids use the discrete
reference solver. Both reductions sample one galaxy.

The [changes by grid](projection_stability.csv) distinguish the total
contrast from the contributions in [projection.csv](projection.csv).
The last halving of the cell size changes the robust sector difference
by −0.00633 dex. Changing the gradient projection from second to fourth
order on the fine grid reallocates +0.00443 dex to the projection term
and the opposite amount to the operator term. The total stays fixed.
The compensated [sphere](projection_sphere.csv) supplies a separate
numerical control. No correction from the sphere enters the disc.

The original manifest passed in the run directory. To check the copy,
run `sha256sum -c --ignore-missing results.sha256` here. The five paths
under provenance refer to the input files at the pinned source revision.
