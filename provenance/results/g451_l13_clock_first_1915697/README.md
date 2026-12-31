# G451 force timing at the first L13 output

Grammar build 1915621 completed in three seconds. It reused the native
ΛCDM build for G451 and relinked the validated force sampling object in
place of the original AMR step object. The hashes of the other objects
matched the native build. The diagnostic binary has SHA-256
`36055e34ea0d402fef037334c4572d0b5c1c82b28099fe72654c3841bccfb96e`.

Grammar job 1915697 waits for the first paired report 1915482. The report
checks the native ΛCDM and QUMOND outputs from jobs 1915476 and 1915477.
If it resolves a gas rotation axis in ΛCDM, the diagnostic samples the
same AMR cells before and after the next gravity solve, at the same
scale factor. It measures the changes in radial gravity, circular
speed inferred from gravity, and the azimuthal speed of gas. The replay
reads the original checkpoint and writes no new snapshots or backups.
If the report cannot resolve the gas rotation axis, the job records
that status and skips the replay. The high-resolution diagnostic was
awaiting the first common output when the job was registered.

We tested the analysis on the archived eight-rank L12 replay at
$z=58.8322$. For radial bins at least two local cell widths from the
centre, with no sample that hits the centre, the maximum changes were
0.001203 dex in radial acceleration, 0.05418 km/s in the circular speed
inferred from gravity, and $2.07\times10^{-6}$ km/s in gas streaming
speed. These values reproduce the [archived measurement](../g451_force_clock_pair_1900233/README.md).
The measurement tests the timing of gravity in the early snapshot.
The comparison for a galaxy with stars requires the same check at
the epoch and radii used in the galaxy analysis.

Nine regression checks passed. A test with a simulated scheduler also
covered one-step replay and the path that skips it when the gas rotation
axis is unresolved. The [Slurm record](slurm.psv) gives the state at
registration.
