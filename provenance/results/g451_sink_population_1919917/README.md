# Black hole counts across G451 restarts

The [restart planner](../../tools/g451_l13_restart.py) can increase the black
hole capacity from 8 to 2,000 slots for the high-resolution zooms and for
the later level-12 runs. The previous [population check](../../tools/g451_population.py)
used eight as the maximum number of live black holes for every output.
A synthetic restart from eight to nine black holes [reproduced the
failure](before.txt) with the earlier planner revision 0a3a93c56fdc.

The validator now reads each output's own effective namelist. It checks
the new capacity against the launch policy and rejects a decrease.
A larger allocation cannot excuse an excess in the earlier output.
The identity, cloud mass, stellar birth and pending AGN source checks
still apply. The validator still stops if an old black hole disappears
without a separate merger audit. This change leaves the simulation
executable, seeding model and feedback parameters unchanged.

The [seven HDF5 tests](sinks.txt) include a full 2,000-slot output,
a 2,001-sink failure, an overfull parent, a policy mismatch and an
out-of-range cloud index. They use synthetic populations and omit
the independent stellar source table and unit checks. The [workflow
tests](suite.txt) and [isolated observer check](staged.txt) passed.
These tests do not establish that G451 has formed a black hole.

Grammar accepted [seven replacement jobs](replacements.psv) after
[scheduler checks](preflight.json). We compared the stored scripts with
the [published source](revision.txt) and checked both the dependencies
and the job numbers in the commands. The [twelve upstream jobs](upstream.psv)
kept their commands, working directories, resources and dependencies.
The L12 planners through redshift 39 still use eight slots. The updated
registrars prepare the later L12 runs. No hydro job was replaced and
these registrations add no simulation outputs. The transaction records
are in `/gpfs/kjhan/RAR_QUMOND/analysis/g451_sink_population_Fpvz7GKw`.
