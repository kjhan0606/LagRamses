# Incomplete 100 Mpc/h QUMOND parent at step 311

Grammar 1772914 failed after 310 complete steps. The rank_12 log
recorded one cell with negative internal energy density, -5.233e-14
in code units at level eight, in the godunov+sync and cooling diagnostics.
The raw internal energy gate aborted the run. No output snapshot exists.
These log labels do not identify the operation that first created the
negative state. The results below cover only the completed prefix.

Job 1773598 checked paired inventories on both levels around cooling
and around stellar transactions. The star and sink populations stayed
empty. The integrated code gas energy increased by 1.98502e-9 from the
first pre-cooling value. The net change across the cooling and heating
module was +2.44720e-13. Neither number is a physical energy in joules.

For each reported step the potential energy term was zero and the printed
ekin agreed with the integral of the total gas energy variable including
internal energy. With E1 the first completed gas energy, (E−E1)/(E+E1)
reproduced econs to within 0.000498 throughout the prefix. The final
printed value of 0.996 does not measure conservation of gas plus gravity.
The composite force is active. This audit cannot close a gravitational
work budget or exclude local transport errors.

Grammar 1773594 and 1773595 repeat both branches at a common step cap of
0.0425. Pressure correction remains off. Branches share the same gravity
executable and gas input. The separate LCDM comparison 1773600 requires
a verified QUMOND endpoint. Jobs 1773601, 1773606, 1773607 and 1773608
address gravity, flow, reciprocal selection and time-step sensitivity.
