# QUMOND external-flux arithmetic on the current solver

Build 1765857 used the current composite FFT source with the
external-flux centering patch. The checked-in Fortran source was
compared byte for byte with the file compiled by the build. Grammar
1765858 checked the complete occupied-AMR fixture and Grammar
1765859 repeated the weak uniform wave. Both jobs passed their
artifact manifests and wrote zero snapshots or backups.

The 32³ and 64³ weak waves agree with the expected parallel,
oblique, and transverse harmonic gains to within 9.02e-9. On the
fixed two-level AMR fixture the largest relative regional RMS force
difference between the legacy and updated binaries is 1.44e-13 in
the weak oblique case and 1.42e-14 at ten times that amplitude.
The maximum weak-case difference between two and four MPI ranks
is 1.25e-14. The zero-external-field comparison gives zero
difference on every occupied region. The initial weak phantom
imbalance is 1.93e-16 on two ranks and 8.70e-17 on four.

The results test the arithmetic update at the native initial force
publication. They do not test the time-dependent force error of an
evolved or regridded galaxy. The active Group 434 calculations use
the original pinned binaries. [First matched AMR comparison](../qumond_external_amr_1765853).
