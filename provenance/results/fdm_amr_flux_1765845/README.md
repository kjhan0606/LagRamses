# Signed FDM boundary exchange and actual parent credit

Grammar build 1765843 and test 1765845 ran the synchronous
HJM-parent and CN-wave-child fixture at revision `f6e6261b`.
There were four completed steps, eight fine CN half-drifts,
and zero gas–FDM clock mismatches. The patch had 4096 fine
octs and 1024 boundary faces in each of the six orientations.
The job wrote no snapshots or backups. The full remote
artifact manifest, including the simulation log, passed.
The [flux and clock report](clock.json) retains per-step data.

Use the sum of absolute face transfers to normalize closure
errors, so opposite-signed currents do not cancel the scale.
The unsigned transfer per fine half-drift ranges from
1.81e-8 to 9.12e-8 in code-volume mass units.

| Diagnostic | Maximum over eight half-drifts |
| --- | ---: |
| Independently recomputed CN relative residual | 5.49e-14 |
| Actual wave change minus modeled face transfer, normalized | 5.01e-9 |
| Modeled face transfer plus requested parent credit, normalized | 1.89e-15 |
| Requested minus realized parent credit, normalized | 5.10e-13 |
| Signed actual wave and parent mass imbalance, normalized | 5.01e-9 |

The mismatch between the actual wave change and modeled face
transfer is at most 0.256 of the CN residual mass bound.
The run demonstrates conservative exchange and nonzero transport
for this synchronous fixture. It does not explain the measured
[force-history difference](../fdm_amr_interface_1765791/), verify
face-by-face signs independently, or test the pending subcycle
predictor and credit register.
