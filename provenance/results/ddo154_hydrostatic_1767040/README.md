# Native periodic halo-density DDO 154 equilibrium

Grammar tasks 1767040_0 (NFW) and 1767040_2 (FDM) completed in three and sixty seconds. The fixed halo density is tabulated as radius in unit-box coordinates and density in code units. The NFW table samples the same nominal photometric halo used in the earlier equilibrium suite. The FDM envelope removes the density of the spherical stationary wave seed outside the matching radius and has zero density inside the matching radius. Both tables are nonnegative. The Poisson field of this density uses the same periodic seven-point operator and zero mode treatment as the gas and stars.

The earlier analytical spherical halo potential and the current periodically repeated halo density have different outer boundary conditions. These new equilibria are specifically the reference for testing the native periodic gas calculation. Both gas iterations reach relative L1 mass residual below 2e-5; the wave relative eigenresidual is below 1e-5. About 0.74 per cent of the gas mass has negative squared azimuthal rotation near the outer taper. This incompatibility is retained in the state.

The compact octant candidate arrays remain in /gpfs/kjhan/RAR_QUMOND/analysis/ddo154_hydrostatic_1767040_{0,2}/equilibrium_octant.npz. The manifest checks these arrays as well as the halo density table. Only small diagnostics and halo tables are in Git.
