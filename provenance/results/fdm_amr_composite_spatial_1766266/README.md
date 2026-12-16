# Spatial refinement of the live composite FDM kinetic solver

Grammar 1766266 evolved the base-32 L5–L6 and base-128
L7–L8 cases using the same CPU build 1766238 as the
archived base-64 composite case. The three histories
have the same fixed physical refinement geometry,
sample the same initial physical modes, and accept
the same 13 gas and wave intervals to scale factor
0.0101. The two new branches preserve the same
synchronous split and frozen-potential convention
as the middle resolution.

The table compares final reconstructed accelerations
on the same 128³ analysis mesh. The denominator is
the regional RMS final acceleration in the archived
uniform 128³ reference for every comparison.

| Region | Base 32³ to uniform | Base 64³ to uniform | Base 128³ to uniform | Adjacent 32³ to 64³ | Adjacent 64³ to 128³ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fine interior | 9.491% | 4.724% | 4.359% | 7.762% | 1.780% |
| Fine interface | 7.206% | 5.120% | 5.110% | 5.937% | 1.327% |
| Coarse interface | 6.127% | 1.095% | 0.389% | 5.575% | 1.045% |
| Coarse exterior | 5.318% | 0.809% | 0.016% | 4.879% | 0.810% |

The differences between adjacent composite resolutions
contract in every region. In the fine-interface band the
difference between the two finer histories falls from
1.327 to 0.601 per cent when comparing their force
changes after subtracting each initial field, using
the same final reference norm. However, the two finer
resolutions retain about 5.1 per cent final force
discrepancy with respect to the fixed uniform reference.
In the base-128 case the force-change discrepancy is
also 5.11 per cent of the final reference force. This
remaining difference thus persists after subtracting
the initial fields. These measurements distinguish
contraction within the composite method from agreement
with a uniform-grid solution at its own resolution.
They do not establish the continuum force accuracy.

The finest run has 2326528 leaf cells and 24576 shared
coarse–fine faces. The maximum relative CN residual is
1.87e-15. The maximum mismatch between the midpoint
interface flux and the fine mass change over a half
drift is 5.71e-16 code mass units. The fine-region FDM
mass gain was 1.748e-7, 1.998e-7 and 2.068e-7 across
the three resolutions. The cumulative signed interface
exchange agrees with each measured fine mass gain
within the registered roundoff threshold.

Slurm reported exit 0 and the original artifact and
input manifests passed checksum verification. The
new branches wrote four HDF5 dumps totaling 1096786768
bytes and no backups. [Numerical diagnostics](convergence.json)
include the full field, Fourier radii up to 8 and 16,
and matched interval and mass records.
