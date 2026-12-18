# Does the gas velocity respond to the force difference?

Grammar 1777943 reads momentum divided by density on the L14 leaves.
Q and N use the same executable, initial gas, refinement parameters
and cosmology. Only use_mond differs. Their audits verify eight steps
of 0.0425 in code time before the saved state. At each position we form
the peculiar velocity difference Q−N and a proxy for it, 0.34 times
the final acceleration difference in code units. We convert both
to m/s with the recorded velocity unit at the checkpoint.

We take spatial differences of both fields on the same fully covered
segments as [the paired force comparison](../peak_common_increment_1777754/).
The table excludes five layers near the patch boundary. The residual
divides the rms of the vector mismatch by the rms of the proxy.

| Separation (pc) | Measured rms (m/s) | Final force proxy (m/s) | Relative residual |
|---|---:|---:|---:|
| 91.13 | 0.045864 | 0.046311 | 0.009654 |
| 364.52 | 0.183455 | 0.185243 | 0.009654 |
| 1458.09 | 0.733830 | 0.740983 | 0.009654 |

The velocity difference follows the force difference closely during
this short interval. The proxy assumes the final force throughout.
It omits its time dependence, advection and pressure differences.
The residual therefore cannot measure integrator accuracy. These
Eulerian differences do not measure rotation velocities.
