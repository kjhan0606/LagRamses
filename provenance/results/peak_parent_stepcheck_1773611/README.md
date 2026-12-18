# Two gravity prescriptions through 310 common steps

Grammar 1773611 matched the integration clocks, expansion factors and
completed source transactions from 1772914 and 1773038. Both used
the same 100 Mpc/h gas box, a GR baryon-only transfer, no CDM and a
code time step of 0.085. Both stellar and sink inventories were empty.
At the common endpoint a = 0.0199804611 (z = 49.0489), the ratio of
volume-weighted rms gravity was 25.1270. At initialization it was 9.1715.
The integral of the total gas energy variable was 109.60 times larger in
QUMOND by step 310. The latter includes kinetic and thermal energy.

The density fields can differ after the initial solve. These are box
diagnostics of coupled evolution, not a local force enhancement at fixed
baryon density. The QUMOND branch failed the positivity check during
the next step (see failure.txt). There is no final paired gas map.
The time step dependence of these ratios is unresolved. The file
matched.tsv contains exactly 310 rows. The associated [energy audit](../peak_parent_energy_1773598)
explains why the printed econs cannot certify energy conservation.
