# Refined FDM Poisson correction against the uniform 256 cubed reference

Grammar job 1766373 completed in 6 min 22 s using the existing
CPU build 1766355 at lagRamses revision 40269310. The base grid has
128 cubed cells and the fine patch has 262,144 cells. The patch geometry
and all 13 accepted gas and wave intervals match the archived runs.
The corrected composite models use the same fine-phase interpolation
at both base resolutions.

The run saves one final snapshot at scale factor 0.0101 and no backups.
The initial AMR density is taken from the archived run with the same
GRAFIC fields and fixed geometry. The phase interpolation rotates the
initial wave at fixed density, and the mean correction changes only
the source subtraction in Poisson. The earlier fine-phase test measured
the induced roundoff in initial wave density below 8e-16 in code units
on the 64 cubed base grid. The initial overlay follows from the initial
mass construction and uses no fresh high-resolution initial snapshot.

The background inferred from the fine potential rises from 0.15542 to
0.99999956. Each step uses the same recorded base and fine mean, close
to unity. The total wave mass changes by -2.38e-16 in code units and
the maximum interface balance error per half-drift is 3.71e-16.

| Configuration | Initial acceleration difference | Final acceleration difference | Difference in the acceleration change |
| --- | ---: | ---: | ---: |
| Archived base 128 cubed before the Poisson correction | 0.1981% | 5.1337% | 5.1172% |
| Corrected base 64 cubed | 0.7162% | 0.7565% | 0.04808% |
| Corrected base 128 cubed | 0.1981% | 0.1935% | 0.007962% |

The entries are RMS differences on the fine side of the interface and
use the final uniform 256 cubed RMS force in that band for normalization.
All forces are reconstructed on a common 128 cubed grid from
volume-averaged gas and wave densities. The difference in the
acceleration change subtracts each run's own initial field. The
archived uncorrected high-resolution run also used the original
parent-wise phase seeding. The isolated Poisson correction at base
64 cubed kept the interpolated phase fixed and established the
dominant source of the previous discrepancy.

Both initial sampling and evolved force differences decrease between
the two corrected meshes. The comparison uses short synchronous
evolution on a fixed periodic patch with one MPI rank. It establishes
neither a convergence order nor force accuracy in a galaxy run.
