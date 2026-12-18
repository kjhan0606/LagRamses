# Common radial coverage before a kinematic test

Grammar 1778409 audited the two DR1 imaging batches and the high
resolution DR2 batch in inputs.sha256. Job 1778383 stopped on empty
status fields. Six outstanding profiles are now listed in pending.csv.
The following counts apply only to the archived imaging review sets.

Ten galaxies passed both provisional imaging cuts. For each we checked
seven supported H I fits, took the smallest outer crossing radius and
counted whole optical annuli one major-axis beam wide inside it. We
verified contiguous edges and at least 80% area coverage in each annulus.
The tabulated pixel area estimates can slightly exceed unity. All three
optical band means were positive within the common radius. Adjacent
rings and overlapping third differences have correlated errors.

| Galaxy with five or more rings | Rings | Current limitation |
|---|---:|---|
| J100342−270137 | 6 | DR1 quality flag 4, possible partial flagging. Force forecasts already exist. |
| J100426−282638 | 5 | Same flag. No archived force table in this batch. |
| J125956−192430 | 5 | The first two radii have outward QUMOND acceleration in the adopted source models. |
| J130235−113803 | 6 | Possible satellite. Already used for forecasts and sensitivity tests. |

The other six galaxies are the [DR1 mock pilots](../rar_p2_wallaby_quadratic_1778368/).
For nine sources the audit checked eight force entries per radius
covering four numerical setups and two stellar prescriptions.
A missing table is distinct from a failed prediction. Neither flag 4
source can be promoted without checking the underlying flagging.
The [DR2 calculation](../rar_p2_dr2h_quadratic_1778380/) uses the
previously studied J130235−113803. None of these checks establishes
an independent confirmation sample or uses resolved rotation data.
