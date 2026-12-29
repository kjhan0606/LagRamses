# Driving the same gas disc along two external field histories

The new experiment starts from the weak-field candidate of
[1894890](../iv_layer_1894901/README.md). Three copies use the same
clock and the same initial velocities, density and pressure. The
external Newtonian field points along positive z and has no imposed
tidal gradient. A cubic interpolation 3u² − 2u³ with u clipped to
[0, 1] raises the field from 0.003 a₀ to 0.03 a₀. The fast history
uses u = (t − 8 Myr) / (2 Myr). The slow history uses u = t / (10 Myr).
Both histories spend their last 10 Myr in the same field. A control
keeps the weak field for 20 Myr.

The primary comparison is slow minus fast in the mean radial velocities
of the three outer rings. Azimuthal motion, vertical motion, pressure,
ring masses and RAR residuals test what else changed. The two histories
have different integrated forcing. This design can test dependence on
past exposure at fixed present field. It cannot separate the rate of
change from accumulated exposure or establish a permanent memory.
These forcing times are illustrative and do not follow from G451.

[Build 1895049](../iv_ramp_build_1895049/) links the experiment into an
isolated copy of the old CPU solver. It changes the field immediately
before the QUMOND source calculation and shortens the CFL step to the
next common time. It aborts if that interval exceeds the computed limit.
The first step uses the original field. [The force log](calls.csv)
also records the solve after writing the snapshot. That solve does not
advance the saved gas. The regular lagRamses executable is unchanged.

Grammar 1895061 verified a 0.1 Myr update. The first force differed from
the starting discrete reference by 8.28 × 10⁻¹⁴ in relative L2. The
relative mass error was 2.22 × 10⁻¹⁶. The first two force evaluations
used 0.003 and 0.003008046 a₀. This tests the clock and the first update.
It does not test the full ramp or establish stability over an orbit.

| Grammar job | Branch | Effective input on Grammar |
| --- | --- | --- |
| 1895061 | First step | /gpfs/kjhan/RAR_QUMOND/runs/iv_ramp_1895061/effective.nml |
| 1895065 | Fast | /gpfs/kjhan/RAR_QUMOND/runs/iv_ramp_1895065/effective.nml |
| 1895066 | Slow | /gpfs/kjhan/RAR_QUMOND/runs/iv_ramp_1895066/effective.nml |
| 1895067 | Weak | /gpfs/kjhan/RAR_QUMOND/runs/iv_ramp_1895067/effective.nml |

Each job checks the namelist and history.in, writes one temporary
snapshot and saves a compact profile, pressure and force record.
The [sudden switch](../iv_eq20_1894903/README.md) provides a separate
test with distinct final fields.
