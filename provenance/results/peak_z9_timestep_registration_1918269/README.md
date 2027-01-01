# Time step sensitivity of QUMOND gas contraction at redshift nine

The matched Newtonian comparison measured contraction at both
apertures at 1.56587% of centres in the QUMOND parent and zero
centres in the Newtonian parent. The QUMOND fraction needs a
comparison at a smaller time step. [Volume measurement](../peak_z9_volume_1893552/).

The diagnostic replay 1893802 found nine disagreements in the
predicted and stored minima at the first gravity kick. For all
nine, the stored momentum agrees with the prescribed impulse,
the two total energies are adjacent binary64 values, and the
stored thermal energy satisfies the original tolerance against
the independent reference. The test rejects changed stored
energies in all nine records. Grammar job 1918292 checks the
complete archived logs against the mass, momentum, energy,
and positivity criteria. Job 1918292 replaces the pending
1918269 and includes the GRAFIC reader imported by the audit.
[Updated dependencies](rebound.psv).

Jobs 1918271 and 1918273 wait for the audit and the first
verified outputs of the G451 L13 writers 1915476 and 1915477.
Both run the same instrumented binary from build 1893705 with
the same QUMOND initial conditions and expansion history. The
code time steps are 0.0425 and 0.02125. Each run writes one
HDF5 snapshot at the first crossing of \(a=0.1\), with an
estimated size of 3.4 GiB. Job 1918275 then measures the
contracting fraction, spatial overlap, and density peak counts
for the two step sizes and checks the original coarse reference.

The scripts match revision
`7fcfe557bac07439c7a4c122f265bd015a5633f2`. The [scheduler record](queue.psv)
and [accounting record](accounting.psv) show the dependencies and
resource requests at registration.
