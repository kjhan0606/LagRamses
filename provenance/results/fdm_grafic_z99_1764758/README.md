# Two FDM wave intervals from lagCAMB transfer modes

Grammar job 1764758 used the signed synchronous density and Newtonian
velocity fields from lagCAMB job 1764263 in a periodic 32³ mesh. The
axion mass was 10⁻²² eV. The CPU solver came from build 1764716. The
earlier job 1764707 stopped before integration because the donor build
preceded a QUMOND source change and failed the source identity check.

Two steps advanced the scale factor from about 0.01000 to 0.01108 and
0.01228. The gas and wave clocks agreed for both intervals. The
relative L2 errors of the saved accelerations against the discrete
Poisson reference were 1.37 × 10⁻¹⁰ and 9.09 × 10⁻¹¹. The relative L2
complex wave errors were 4.50 × 10⁻¹⁶ and 3.70 × 10⁻¹⁶, with a relative
wave mass change below 5.56 × 10⁻¹⁵ in each interval.

Replacing the second force input with the initial gas density shifts
the reference force by 1.43 per cent in L2. Replacing the wave density
shifts the reference force by 7.90 per cent. Each comparison holds the
other source and the scale factor fixed. Both shifts exceed the
numerical tolerance, so the replay distinguishes each refreshed source
from its stale counterpart under the tested inputs. The result verifies
the discrete evolution for two steps. Galaxy formation, time resolution
and the nonlinear density convention require separate checks.

The run wrote three HDF5 snapshots of 7,679,936 bytes each and zero
backups. The checksums refer to the original run directory and include
files outside the compact archive.
