# Fixed-grid QUMOND pilot with the common gas flux kernel

Grammar 1780445 completed both updates and failed its original log
reader. The reader interpreted the worst cell index as the minimum
energy and tested the energy as if it were the deficit. Grammar 1780465
verified the original inputs and binary, corrected the column indices
and audited the unchanged logs. It did not repeat the simulation.

The first gravity kick and flux transport closed the volume-averaged
energy budget to 4.24e-26 in code units. No face needed limiting in the
two steps. With native stellar sources enabled, stages 4 and 5 precede
the final kick. Stage 6 is after that kick and before cooling inside
qumond_stellar_endpoint. Its minimum internal energy was 1.657e-12
or greater. The composite field residual was at most 6.32e-13.

The level-9 slot was empty. This test covers neither AMR interfaces nor
a cosmological MOND transfer function. The initial gas is the existing
baryon-only phenomenological model with a Lambda background.
