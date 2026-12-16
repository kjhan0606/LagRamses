# Matched reflecting control for the HJM–wave boundary

Grammar 1766122 compared the native connected HJM–wave
boundary with a reflecting diagnostic on the base-64 fixed
patch. Both cases used CPU build 1766119 at revision
`1e9b4b5e`, the same density and velocity inputs, and the same
13 synchronous parent and fine intervals. The native control
reproduced the archived connected density arrays within the
registered tolerance. All states used the same physical
mask and the same output scale factor 0.0101.

The reflecting diagnostic replaces the fine CN boundary
ghost with the center-value Neumann closure and suppresses
the corresponding parent density credit. The coarse HJM
continuity operator already carries zero direct flux into
covered cells. This changes the fine boundary condition
and its paired transport together.

| FDM mass diagnostic | Connected | Reflecting |
| --- | ---: | ---: |
| Number of boundary faces in each half-drift | 6144 | 6144 |
| Fine-region mass change, code units | 1.6204e-7 | 1.80e-19 |
| Uncovered-region mass change, code units | −1.6204e-7 | −7.19e-16 |
| Maximum relative CN residual | 6.60e-16 | 5.72e-16 |

The connected run transferred 1.6204e-7 signed and about
2.1752e-07 unsigned mass in code units across all faces.
The reflecting run had no boundary credit or physical flux
through those faces. Its maximum measured fine mass change
over one half-drift was 2.01e-20 code units. In both runs the
absolute global FDM mass drift was below 1e-15 code units.

| Comparison of final accelerations | Fine interface | Coarse interface |
| --- | ---: | ---: |
| Connected HJM–wave versus all-wave | 2.573% | 0.322% |
| Reflecting HJM–wave versus all-wave | 2.692% | 0.666% |
| Reflecting versus connected HJM–wave | 0.458% | 0.513% |

The comparison uses the same periodic Poisson reconstruction
and the reference final acceleration RMS of the base-128
all-wave history for all denominators. Reflecting the fine
boundary changes the force but does not recover the all-wave
result. The all-wave base FFT also transports density through
covered parent cells and propagates their amplitude changes
to the fine level. The current experiment does not isolate
that path from other differences in the coarse evolution.

Astra 6.3 reviewed the design and supported the paired
same-binary test. The review stressed that reflection removes
physical transport and is suitable only for attribution, and
that the signed and unsigned exchange and both regional mass
budgets must be checked. The implemented option is off by
default and guarded to synchronous two-level fixed-map runs.

Slurm reported exit 0 for the build and the experiment.
Checksums passed for the input and output artifacts. The job
wrote four HDF5 snapshots totaling 270284672 bytes and no
backups. [Mass and regional force diagnostics](reflect.json).
