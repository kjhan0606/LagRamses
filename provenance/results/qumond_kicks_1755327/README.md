# Physical sink trajectories and energy at birth

Grammar 1755327 at e9d6ef7 read the [three saved runs](../qumond_fresh_1755254/README.md)
without another evolution. Each run has 17 composite publications. At each
publication we integrated the periodic top-hat overlap with every leaf
and used the volume fractions to gather the exported field. The maximum
absolute error in acceleration in code units was 5.97e-19 for the fresh
case and 8.33e-17 for the preloaded control. These are upper bounds
rounded up. Agreement tests the gather, not the underlying field accuracy.

The kick-drift-kick reconstruction and the exported positions agreed to
the precision of the stored tables in all five post-birth steps and all
eight preloaded steps. The empty control had no trajectory. We used the
post-source velocity at the start of each step and the intermediate
velocity at the endpoint field solve. We also checked the final momentum
and kinetic energy against the post-feedback inventory.

At creation the gas lost 3.36548e-15 in total energy and the new body
gained 3.20863e-15 in kinetic energy, in code units. The difference is
1.56857e-16, about 4.66 percent of the removed gas energy. In
[the sink routine](../../../patch/lagRamses/sink_particle.kjhan.f90)
the new body inherits the donor velocity, and gas density is reduced
at fixed specific internal energy and velocity before the conserved
variables are restored. This removes internal energy with the gas.
The difference is consistent with that term. The inventories alone
do not independently measure the donor temperature. The first AGN
heat deposit occurred one step later. No assumption about radiation
of the birth energy is made here.

The exported TSV checksums were first collected during postprocessing
and verified again after reading. They use paths relative to
/gpfs/kjhan/RAR_QUMOND/runs/qumond_fresh_1755163. The original run
manifest covers the inputs and logs. [Numerical results](kicks.json).
