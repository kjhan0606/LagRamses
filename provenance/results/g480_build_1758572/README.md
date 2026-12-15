# Group 480 diagnostic reader build

Grammar 1758572 compiled lagRamses 9caad937 with [test-only instrumentation](../../tools/g480_instrument.py) at e9f67530. Job 1758547 exhausted 16 GiB during compilation. The retry used the same script with a Slurm memory override of 32 GiB and completed in 168 seconds. The [binary hash](artifacts.sha256) identifies the result at `/gpfs/kjhan/RAR_QUMOND/builds/g480_reader_1758572`.

The reader counts fine sites in the shifted L8 target cells before displacement. During particle redistribution it measures the particle counts in exact one-fluid mass bins and two order-independent signatures of the position, velocity and mass tuples. The [reader analysis](../../tools/g480_reader.py) checks the initial AMR leaf census, signatures and gravitational solver logs separately. This binary is restricted to the Group 480 DMO diagnostic. Build success establishes no measured particle or force result.
