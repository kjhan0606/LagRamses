# The LCDM control fails the thermal check before the target at z = 71.08

Grammar 1805142 read the logs of all eight MPI ranks on each branch.
The last verified LCDM checkpoint for the 100 comoving Mpc/h experiment
is output 00002 of job 1793479, at a = 0.01169987779057892 and step 175.
All 166 updates in that segment passed the post-synchronization check.

At 01:50:42 KST on 22 December, job 1793735 had already logged 565
negative cell updates on six ranks. All were level-8 leaves after
hydrodynamic transport and gravity synchronization, before cooling.
The most negative reported internal energy density was −1.337e−15 in
code units. The root rank first reported an event at step index 278
(z = 76.832) and reported events on all 56 updates from
that index through 333. The other ranks lack timestamps. Counts are
lower bounds over the recorded log prefixes and can include repeats
of the same cells. See report.json for each prefix length and digest.
These logs cannot assign the cause to a particular operator.

The [time estimate](../zoom_outlook_1805127/) describes the scheduled
write. The launcher rejects any godunov+sync warning, even if cooling
restores positive values. Do not use a file from this segment as an
accepted checkpoint. The QUMOND branch has its own validation.

The first updates of the separate Group 451 and 434 LCDM zooms had
no such alerts. Their reconstruction, Riemann solver, pressure option
and expansion-step cap agree with the control. Neither first update
tests their evolution to low redshift. The 100 Mpc/h control cannot
establish stability of those zooms.
