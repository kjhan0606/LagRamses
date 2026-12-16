# Time refinement of the two-rank HJM–wave calculation

Grammar job 1766447 completed in 9 min 48 s with exit 0 and passed the
input and artifact checksum checks. The base 128 cubed grid,
fixed refined patch, two MPI ranks, supported coarse quantum pressure,
and two wave substeps per parent interval match job 1766416_2.
The expansion step cap was halved. The parent intervals increased
from 13 to 26 between the same initial and final epochs. The run
reused the existing initial snapshot and saved one final snapshot
at a=0.0101, with no backups.

| Fine side of the interface | 13 intervals | 26 intervals |
| --- | ---: | ---: |
| Final RMS force discrepancy relative to uniform 256 cubed | 0.589317% | 0.589286% |
| RMS error in the force change relative to uniform 256 cubed | 0.473721% | 0.473682% |
| 95th-percentile error in the force change | 0.797277% | 0.797326% |

All values use the final uniform force RMS in the same region
as the denominator. The difference of the two final AMR force
vectors has an RMS of 0.000479 per cent of that denominator.
The subtraction of the shared initial field gives the same
difference for the force changes. The change of interval alters
the force by about one thousandth of the residual relative to
the uniform solution. The two-rank trace retains matching
gas and FDM clocks, nonzero remote flux, and the same full
density background at both AMR levels. The wave mass changes
by -1.47e-15 in code units.

The independent source decomposition in job 1766451 places
86.3 per cent of the signed force contribution to the difference
between the two spatial resolutions in the fine-interface band.
The component projection attributes nearly all of that force
difference to FDM density. The half-step test excludes the
large accepted interval as the dominant cause in this fixture.
It does not separate wave initial sampling from the spatial
interface discretization.

Astra reviewed a spatial diagnostic which keeps the normal ghost
interpolation and adds transverse slopes of density and unwrapped
action from the uncovered parent neighbor. The slopes sample the
same predictor epoch and account for the transverse location of
each fine child. The diagnostic retains the legacy covered father
treatment, where the last fine restriction supplies the parent
state. The midpoint mass flux and the Crank–Nicolson right hand
side must use the same reconstructed ghost. A fixed-patch
comparison must verify MPI halo availability, affine recovery,
positive density, and closure of remote signed mass transfer.
