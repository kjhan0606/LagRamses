# Expected epochs for the uniform parent survey

Grammar 1790852 used 221f9d41 and the Friedmann table loop in e270ee73.
It used the density parameters rounded in the IC header, including the
small curvature term. The nominal step in supercomoving time is 0.0425.
The interpolated scale factors agree with the existing steps 8, 160
and 621 to a relative tolerance of 1e−11. See summary.json for the
first crossings of a = 0.02, 0.05 and 0.10.

The step-1448 prediction of a = 0.10003091600664463 is conditional on
the time step staying at its cap. Check the field output before using
this value in the companion ΛCDM calculation. Equal scale factors
do not imply equal proper ages in the two backgrounds.

The original source extracts, clock table, input log extracts and full
manifests are at /gpfs/kjhan/RAR_QUMOND/analysis/peak_parent_clock_1790852.
This directory also contains the original Fortran extracts, including
whitespace covered by the checksums. Run `sha256sum --strict -c artifacts.sha256`
to verify the archived copy.
