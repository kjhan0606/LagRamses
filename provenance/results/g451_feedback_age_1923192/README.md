# Stellar feedback across a G451 QUMOND restart

The nine [small-box snapshots](../g451_q_transition_1919507/snapshots.sha256)
sample two outputs of each continuous trajectory and the corresponding
stopped and restarted calculations. Two readers share the L13 cut.
The labels L12 and L13 identify the executables under test. The box
uses a stellar efficiency of 0.30. Its stellar ages cannot date the first
stars in the G451 zoom.

## Reproducing the earlier failure

Grammar [1921495](prior.psv) wrote all three partial comparisons.
The [assertion](previous-error.txt) failed when it compared a dictionary
with its JSON reference. The two sink cloud groups use integer keys
−1 and −2 in memory. JSON stores these keys as strings. The
[replay](compare_reference.py) restores the two integers at both epochs.
All fields in the original comparison then [match exactly](reference-replay.json)
for each reader. Changing one cloud count still fails the comparison.
The recovery leaves every numerical tolerance unchanged.

## What the stellar clocks measure

Grammar 1922801 checked [proper birth times](birth-times.json) against
the event logs. All three read paths agreed with their continuous runs
for 33 stars present at the cut and 32 born later. The oldest star at
step eight had an age of 1.93038 Myr. The birth clock alone cannot tell
us how much of that interval has contributed to stellar feedback.

The [source routine](../../../patch/lagRamses/stellar_ramses_runtime.f90)
advances indtab when it commits a feedback interval. We reproduced an
undetected reset from 0.1 to zero in a synthetic star with ID 19.
The [updated validator](../../tools/g451_population.py) follows stellar
IDs through a permutation, rejects a decreasing processed age and
checks mass loss against age advancement. It also rejects processing
past a star's proper age when the checkpoint supplies the QUMOND time.
The [tests](tests.txt) cover the storage format, missing and invalid
ages, a newly formed star at age zero and changes in sink populations.

## Verification on Grammar

[Job 1923192](scheduler.txt) uses [revision 8d96d9c39](revision.txt)
to read the same nine snapshots and compare the two feedback clocks,
mass return, element transfers and black hole feedback. The
[request](preflight.json) uses three CPUs and 6 GiB for five minutes.
It writes no new simulation outputs and changes no production job.

At 04:20 KST on 2 January 2027 the job was [waiting for priority](pending.json).

## Measured restart differences

[Job 1923192](measured/accounting.psv) completed in 11 seconds. We verified the [manifest](measured/artifacts.sha256)
and compared the [three results](measured/summary.json). All three readers
reproduced the original comparison metrics. The [stellar clocks](measured/clocks.json)
agreed exactly between continuous and restarted trajectories. All 33
existing stars advanced their feedback clocks. Of the 32 new stars, 24
advanced and eight had age zero at the output. The maximum unprocessed
age was zero at both outputs. The oldest star reached 1.93038 Myr.

Stellar mass return and the element totals agreed exactly. The largest
absolute change in the birth metallicity of 28 new stars was
1.301 × 10⁻¹⁸, or three floating-point spacings at most. This accounts
for the different final stellar hashes. The scaled differences were
1.901 × 10⁻⁹ for gas, 3.078 × 10⁻¹³ for acceleration and 2.648 × 10⁻¹⁵
for deposited AGN energy. This test covers four steps after the restart
in a small volume. The [G451 check](../g451_feedback_replay_1923278/)
uses the production outputs.
