# DMO restart before particle tree construction

Grammar 1774138 read the third checkpoint from 1756863 in chunks of
1,048,576 particles and grouped the raw kinetic energies by the stored
particle level. The direct sum was 0.0026028657281699495 in code units.
The 24-rank reader in 1774122 gave 0.0026028657281699594 before routing
and 0.0026028657281698883 afterwards. All three checks returned
134,217,728 particles, unit total mass and an identity sum of
9,007,199,321,849,856. The [checkpoint audit](../dwarf_continuity_1773812)
also checked unique IDs in the file.

These totals test the read and redistribution. They do not test individual
ID associations in memory, particle tree membership, the subsequent
load balance, or the first force evaluation.
