# G451 hydrodynamic initialization with a common compact mask

Both native lagRamses jobs read the [compact G451 inputs](../g451_compact_reader_inputs_1802602/) and advanced the first gas step. The ΛCDM reader counted all 29,080,066 predicted CDM particles. The baryon-only QUMOND run counted zero CDM particles. The passive tracer selects the same 10,128,384 initial fine cells in both models. The tracer inventory agrees with the integral of the respective initial gas densities to relative differences of -1.67e-08 for ΛCDM and 2.43e-08 for QUMOND. Neither run wrote a snapshot. The largest recorded relative QUMOND solver residual was 8.01e-10.

These initial steps test the reader and evolution on a reduced AMR region. The tracer masses need not agree across models because the backgrounds and transfer functions differ. The test does not measure late-time contamination or force convergence in a disc.
