# Matched-epoch FDM wave continuation on the 512-cubed parent

Grammar job 1767746 completed at a=0.011511148041794823 (z=85.87230816328547), matching the HJM job 1767742. Fifty accepted intervals advance the z95 restart from coarse step 21 to 71. The gas and wave clocks agree in every interval, with no zero calls or changes after timestep selection. The maximum recorded wave-mass error is 1.40437e-9 and the maximum gas-mass error is 1.77e-15. The final gas density stays positive.

The wave-function outer-Nyquist power fraction is 0.00330924. The maximum principal phase differences across neighbouring cells are 2.84927, 3.03865, and 3.14156 rad along x, y, and z. The mass fractions above 0.9 pi are 1.07e-6, 2.86e-5, and 2.61e-4, respectively. The nonzero high-phase-gradient mass and high-wavenumber wave power limit the use of the 512-cubed solution as a reference. The exact propagation clock and mass conservation test do not establish spatial convergence. The paired common-grid force comparison is job 1767748.

The run writes one new HDF5 endpoint and no backup. The original artifact manifest hashes the complete snapshot and run log at the recorded GPFS path. The compact archive contains the small numerical diagnostics and pinned configuration; it does not duplicate the snapshot.
