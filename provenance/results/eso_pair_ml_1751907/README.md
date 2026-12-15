# Stellar normalization as a continuous constraint

Grammar 1751907 completed on grammar022 in 32 s with 1459192 KiB
peak step memory. The 256 cubed reference used the same
[aperture and mass sources](../eso_pair_sources_1751832/README.md)
as the [combined field solution](../eso_pair_forces_1751856/README.md).
Separate linear Poisson solves reproduce the positivity flags and
all defined maximum log mismatches at the fiducial stellar normalization.

Let G and S be gas and stellar inward accelerations, with S calculated
at a stellar mass-to-light ratio of 0.5. Write t = M/L divided by
the sum of M/L and 0.5. Then f = (1−t) G + t S is proportional to
the baryonic acceleration. Enforce f >= 0 and 10^delta f >= f_opposite
on both sides for every measured direction. The closed interval [0,1]
permits pure gas, pure stellar gravity, and simultaneous zero forces
as a relaxation. A nonempty interval alone would therefore require
a strict positivity check. An empty interval rules out every positive
constant M/L under the adopted source assumptions.

The [bounds](products/limits.csv) use both reference frames in every row.
The column covered records H I support independently of the allowed
interval. A bisection over 0 to 12 dex gives the lower bound after 48
steps. Empty numeric entries for the minimum denote no feasible solution
up to 12 dex. The endpoint columns are empty for excluded tolerances.
The [components](products/components.npz) store gas and stellar accelerations
in m/s² by frame (raw, origin-subtracted), radius, side, and ray pair.
The masks record H I support by radius and pair.

With the photometric origin, both radio maps, and common coverage,
the smallest lower bounds are 0.18974 dex at 152 arcsec for ESO 300-G014
and 0.42667 dex at 40 arcsec for ESO 302-G014. Restricting stellar M/L
to 0.3 through 0.7 raises the bounds to 0.20279 and 0.74606 dex.
No nonlinear QUMOND field is interpolated in stellar mass. The calculation
tests a necessary Newtonian baryon condition for the RAR experiment.
