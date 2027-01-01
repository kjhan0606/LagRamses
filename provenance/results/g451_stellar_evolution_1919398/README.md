# Stellar births after restarting a QUMOND calculation

Grammar job 1919398 evolved a small gas box on four MPI ranks. It used
the [Philox sampler](../g451_stellar_draws_1919376/README.md) and the
QUMOND solver from job 1916390. Both trajectories began with the same
gas. One ran for eight steps and the other resumed from the output at
step four. Both included cooling, enrichment, stellar feedback and black
hole accretion and feedback. The exercise used a stellar efficiency of
0.30 to produce events rapidly. The G451 zoom uses 0.01.

The first output contained 33 stellar particles and two black holes.
All 32 later births agreed in step, refinement level, identifier and
initial mass. After eight steps, the two calculations gave identical
stellar masses. The largest difference in a gas variable divided by the
maximum absolute value of that variable on its level was 1.83e-9. The
corresponding maximum across the force components was 3.76e-13.
The [restart comparison](restart.json) gives the individual fields.

The [continuous run](result.json) recorded 228 stellar updates and
checked all 11 element transfers per update. The sum of gas, stellar
and physical black hole mass, corrected for the radiated fraction of
accreted mass, varied by 1.56e-15 in code units. The archived sampler
also produced 65 particles, but their combined final masses were
0.00632640 and 0.00631031 in code units for the original and Philox
runs, respectively. One realization cannot establish a shift in the
mean star formation rate.

We [removed the three test snapshots](cleanup.txt) after comparing
them. Run `sha256sum -c local.sha256` here to verify the compact
records. The full manifests refer to the [run directory](policy.txt)
on Grammar. No production executable or restart input changed.
