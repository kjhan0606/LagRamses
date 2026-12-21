# Initial CDM positions in the common L14 volume

The [input comparison](peak_ellipsoid_inputs_2026-12-21.md) found
a 5.22% relative change in the spatial fluctuations of the ΛCDM gas
density when we increased the size of the high-resolution region.
For the same 8,993,080 L14 lattice sites, compare the displacements
and velocities of the particles before the first time step.
This measures how much the input changes even before we solve for
the force on the two meshes.

[The calculation](tools/peak_ellipsoid_cdm.py) uses the single
precision rounding of the GRAFIC reader. The two boxes have the
same shift. Report the rms vector displacement between the two
realizations in L14 cell widths. Compare the fractions of particle
centres and cloud-in-cell stencils that change their integer index.
These fractions are sensitive to crossings very near boundaries.

Independently assign the mass of each common particle to eight
neighbours and verify the total across a padded mesh. Half the L1
difference of the two mass fields divided by total mass measures
how much mass would have to change cells for the fields to agree.
Report the centred density difference on the original mask and
subregions. The calculation omits buffer particles and the external
density. It cannot predict the entire acceleration difference.

## Related launches

All three runs use revision 174aead2 and the effective inputs and
storage estimates in the [launch record](peak_ellipsoid_inputs_2026-12-21.md).
The time limit is three hours and the request is 32 GiB per MPI rank.
Grammar jobs 1800693 (ΛCDM), 1800694 (QUMOND) and 1800695 (Newtonian
gas) must all succeed before 1800696 compares the accelerations.
The CDM analysis only reads initial conditions and can run separately.
