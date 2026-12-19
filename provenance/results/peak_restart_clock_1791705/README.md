# Fine steps after a restored endpoint

Grammar 1791705 linked the test main program to both sets of
[production objects](../peak_energy_build_1791684/). The unmodified
update_time routine passed on both. A synthetic expansion history
exercises step zero, initialization of the mass and energy references,
a later endpoint with a nonzero integral, a second fine call with a
different potential and the next normal coarse update. The pending
flag clears on the first call. An output marker survives that call.

The test sets the counters directly. It checks the accounting code
in isolation. It cannot verify how the HDF5 reader selects the flag.
