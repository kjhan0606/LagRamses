# First matched-epoch ΛCDM and baryon-only QUMOND zoom outputs

Grammar job 1765633 completed with exit code 0. The ΛCDM gas plus CDM
run saved one verified HDF5 snapshot at a=0.011511148041795236,
z=85.8723081633. The HDF5 file has 24,852,871,064 bytes and remains
in its original GPFS run directory. The file contains AMR, gas,
gravity and particle groups. The 4-step run continued beyond the saved
epoch without writing another scheduled snapshot. The exact binary
and effective namelist are identified by the original job manifests.

Grammar jobs 1765635 and 1765696 completed with exit code 0 and use the
same ΛCDM snapshot and the verified QUMOND snapshot at the same scale
factor. Both evaluate existing snapshots and write no new snapshots.
The density comparison volume-averages gas onto the full 256³ parent
mesh and compares Fourier shells. The thermal and resolution diagnostics
use the registered original ΛCDM target mask. The two cosmologies share
primordial phases but have different transfer functions, matter content,
background expansion and evolving density fields. The comparison is not
an isolated measurement of the gravity-law change.

For Fourier modes 1<=|j|<2, the initial QUMOND baryonic density RMS is
sqrt(0.0002376766)=0.01542 times the ΛCDM RMS. At the common endpoint,
the corresponding ratio is sqrt(0.0004741745)=0.02178. Relative to each
model's own z=99 initial field, the QUMOND and ΛCDM shell amplitudes are
1.6837 and 1.1920. The amplitude growth does not assign a causal role to
the gravity operator, because the initial transfer functions and
backgrounds differ. The input QUMOND density power is especially small
on shorter scales. In the next shell 2<=|j|<4, the QUMOND endpoint-to-
seed RMS amplitude ratio is about 29.1 and the cross-correlation with
its seed is 0.0756. This is a warning that a large ratio can be dominated
by a tiny initial denominator and newly generated or numerical modes.
The origin of those modes is not established by this comparison.

At the original fixed zoom mask, the mass-weighted rms peculiar gas
speeds including bulk motion are 13.157 km/s for ΛCDM and 0.718 km/s
for QUMOND. The mask is an initial ΛCDM-selected region, not an
identified QUMOND galaxy. The stored thermal table distinguishes bulk
and residual motion. At the finest L12 leaves inside that mask, the
minimum gas-only Newtonian Jeans-length proxy is 4.046 cells for ΛCDM
and 4.917 cells for QUMOND. Coarser L10 and L11 leaves in the mask have
values below four cells in both cases. The proxy does not establish a
MOND stability criterion or convergence of the AMR force, stellar or AGN
feedback, or any galaxy-scale observable.

The QUMOND and ΛCDM snapshots contain tens of millions of mesh leaves,
not a verified million-particle galaxy. No galaxy, rotation curve, or RAR
has been measured in this early-time comparison. The scalar modes and
thermal differences are descriptive under the selected initial
conditions and do not provide statistical uncertainties or an inference
between cosmologies. The three-arm control and density-site analyses
were already submitted separately and are needed before interpreting
the short-scale power.

The exact inputs, output policies, scripts and hashes are in the paired
subdirectories. `pair/artifacts.sha256` and `jeans/artifacts.sha256`
verify their compact products in their own original run layouts. The
original checkpoint directories and existing snapshots are preserved.
`archive.sha256` checks the compact archive from the repository root.
