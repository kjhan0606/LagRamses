# First sink capture in the G451 QUMOND calculation

The G451 QUMOND runtime enables composite sink sources and sequential
seeding. The [first native step](../g451_l13_subgrid_contract_1914693_1914869/)
contained zero black holes. The binary from job 1914869 contains the
guard in merge_sink that stops when the FoF grouping would reduce the
sink count. The case concerns numerical capture at the code's merger
radius. Having two black holes alone does not trigger the guard.

## Native probe

Grammar job 1920013 uses the same G451 QUMOND binary and the initial
gas fields from the [two-sink periodic control](../qumond_mpi_sink_pair_1763394/).
It compares the original separated sinks with a close pair of the same
masses and nonzero relative velocity. Each case has its own single-rank
step on one CPU with 2 GiB per task and no reachable dump.
The driver checks that the control finishes and that the close case
reaches the named merger guard after recording both live sinks.
The maximum time is eight minutes and the diagnostic allowance is 256 MiB.
The [effective inputs](output_policy.txt) and [source digests](parents.sha256)
identify the staged data. The [scheduler test](preflight.txt) gives an
estimate for the two parallel cases. The [live accounting](slurm.psv)
records the job and the superseded one-core registration. The probe was
pending at registration.

## Astra 6.3 design review

Astra recommends retaining the current FoF grouping and survivor
selection. The first sink update at a synchronized endpoint can apply
one capture transaction after the final gravity kick and stellar mass
return. The transaction needs a complete map of incoming and surviving
IDs, followed by reconstruction of the sink clouds and Bondi sampling.
Sequential seeding follows the capture and feedback stages.

Check the group mass, momentum and centre of mass in the periodic box.
The audit also needs the sums of stored fuel, feedback energy and all
pending AGN channels on either side of compaction. Record the loss of
relative kinetic energy separately from the AGN budget. Rebuild the
force from the synchronized gas and sink sources for the next step.
The first integration check of support for a capture should compare
continuous and restarted calculations on one and four ranks. It should
follow the remnant ID, both feedback budgets and the refreshed force
into the next common step.
