# QUMOND parent-grid force residual across coarse–fine interfaces

Grammar job 1766497 used the same SHA-256-verified executable as the
active Group 434 QUMOND zoom. It ran Newtonian and QUMOND gas on a
fixed two-level periodic hierarchy at redshift 49, using two timesteps
and their half-step repeats. It verified both input and output manifests
and completed with exit code zero. No RAMSES snapshots or backups were
written. The reference uses the filtered parent baryon-only GR initial
condition and zero external field.

The interface diagnostic subtracts a spectral reference averaged over
each leaf, then takes the fine-minus-coarse residual across each of 384
equally weighted fine subfaces. The relative vector RMS divides by
the reference RMS over the two endpoints with the same subface
multiplicity. The normal points from coarse to fine.

| Field | Relative vector residual jump with 128³ spectral reference |
| --- | ---: |
| Newtonian | 3.056% |
| QUMOND | 3.494% |
| QUMOND minus Newtonian | 3.508% |

For QUMOND the normal RMS is 5.586e-8 and the transverse vector RMS is
9.829e-8 in code acceleration units. The signed normal mean is
-5.230e-9. Changing the projected nonlinear reference from 64³ to 128³
changes the QUMOND interface jump by 0.0216% of the 128³ reference RMS.
This is a resolution sensitivity of the spectral reference, not a
rigorous bound on its continuum error.

The measured jump includes source averaging, mesh resolution, force
reconstruction, and reference sampling. It is not a direct measurement
of a Poisson face-flux conservation defect, and the fixed parent grid
does not establish force accuracy for a later evolved galaxy. The
gas-only Newtonian run is a gravity control.

Earlier job 1766488 failed before a first step with the archived older
executable at its Newtonian Poisson solve. The old source precedes the
correction for residual mean in weak periodic sources. The log lacks an
error code, so the precise cause has not been established. The successful
job used the modern zoom binary and kept both output clocks suppressed.
