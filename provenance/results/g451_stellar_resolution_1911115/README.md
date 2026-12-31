# G451 resolution at the stellar centre used for the RAR

The analysis measures resolution about the same stellar group that
defines the centre of the rotation curve. It checks that the RAR
result and the resolution analysis use the same paired output and
that the stellar group agrees with the native particle inventory.
In Lambda CDM it bounds the enclosed gas mass and counts the finest
and coarser CDM particles within the allowed range of radii at
200 times the critical density. In QUMOND it reports the baryonic
mass in proper apertures about the selected group.

Grammar job 1911115 ran source revision
b553e099588638213fb6d9d1ca370ca33c39bb7d against the paired output
at redshift 48.982113 and the RAR report from job 1910616.
The native particle files contained no stars in either model, so
there was no stellar-centre measurement at that epoch. The analysis
reproduced the [gas-centre overdensity bounds](../g451_overdensity_1911018/).
Eight numerical tests passed. A synthetic stellar group verified
that the analysis uses the centre selected for the RAR. The test
also checked that inconsistent group information is rejected.

Grammar job 1911116 verified the downstream dependencies. The
resolution job awaits a successful paired-output analysis and a
terminal state for the RAR job. If the RAR submission fails, the
resolution job can still measure the gas-centre quantities. The
hydrodynamic integrations proceed independently of these analyses.

At redshift 39, jobs 1910627 and 1911057 will produce the RAR
diagnostics and measure resolution about the gas peaks, respectively.
The continuation job 1911142 superseded job 1911058 and requires
both snapshot checks, 1910331 and 1910332. The continuation includes
the stellar-centre measurement from redshift 29 onward when a
suitable group is identified.

The checksummed results are under the Grammar analysis directories
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_resolution_1911115`
and
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_forward_1911116`.
