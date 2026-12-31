# Replay of the first matched G451 checkpoint report

Grammar job 1914634 checked the first-output diagnostic using the archived
ΛCDM (1801900) and QUMOND (1801899) snapshots at a = 0.011699877790578905.
The job used revision 9e43208b53270282bfe2fb1718994c8840f32edd and finished
in 51 seconds. Its [replay check](replay.txt) reproduced the earlier ring
measurements at each gas centre. It read the existing files and wrote
compact analysis tables.

Both archived L12 branches had zero stellar particles. Neither branch
had adjacent resolved samples with coherent azimuthal streaming at the
tagged-gas density maximum. The report records the sample radii, the
local gas kinematics and the criterion flags for each centre.

The [report](report.json) also records the four- and twelve-step
forecasts for integration to the archived redshift-49 reference and to
redshift 39. The estimate omits the shortened last increment and uses
logarithmic expansion for ΛCDM and supercomoving time for QUMOND. These
forecasts apply to the measured L12 runs. The L13 report uses the
corresponding timings once its own paired outputs exist.
