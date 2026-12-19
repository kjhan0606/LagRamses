# Changing the velocity slope limiter

The only change from [1791330](../peak_birth_release_1791330/) was
slope_type = 9. The control finished eight steps. The second run
allowed the L6 parent to refine at early times. Its L7 cells produced
stars at index 1. At index 3 it had 638 stellar particles and zero
physical sinks. Its gas and stellar masses were 0.997419661527266
and 0.002580362720793073 in simulation units.

At index 4 five L7 cells had negative internal energy. The lowest
value on rank 2 was −2.477e−7. Neither changing the Riemann solver
nor limiting slopes suffices for both hierarchies at a step of 0.05.
No pressure repair was applied. This failure is distinct from the
L6 failure before the formation of any star. The test encourages star
formation and uses a synthetic overdensity at z = 49.
