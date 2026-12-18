# First nine steps of the compact L14 QUMOND zoom

Grammar 1776625 ran for 1 h 32 min with 16 ranks. The run started at
z = 99 with baryons alone and a Λ background. Each step advanced the
code clock by 0.0425. The median cost of steps two through eight was
520.21 s. The maximum reported relative solver residual was
9.991 × 10⁻¹⁰ against the limit of 10⁻⁹.

At step eight, a = 0.01007596192292711, the HDF5 file contains
47,607,589 leaf cells across L8–14. The audit read the full file.
Density and specific thermal energy were positive. Integrated gas mass,
gas energy, level and region tracers and the volume-weighted RMS force
agreed with the synchronized inventories to their specified tolerances.
The file occupies 10,653,558,992 bytes on Grammar. The checksum is in
full.sha256. The ninth step supplies an independent endpoint for a
one-step restart from that file.

The total gas mass changed by about 6.1 × 10⁻¹³ between the first and
last recorded endpoints. No stellar or sink population formed. The
feedback and enrichment switches therefore provide no test here of
how those processes affect a galaxy. The standard energy diagnostic
reports zero potential energy in this run. Its econs ratio cannot
measure conservation of the full QUMOND energy.

The input `t_star=0` does not disable star formation in this build:
`eps_star=0.01` and `n_star=1` make `read_hydro_params.f90` set
`star=.true.` and compute a star-formation timescale of about 5.17 Gyr.
The input also enables sink creation, AGN feedback, cooling and metal
handling, while disabling radiation transport and dust. These settings
only describe the enabled paths; the absence of formed stars and sinks
in this early test means it does not validate stellar or AGN feedback,
metal production, or their effects on an evolved galaxy.

The global force RMS ratio to the uniform parent stayed within 8 × 10⁻⁸
of unity. Most of the volume lies outside the zoom. This ratio does not
test force errors in the target or at a refinement interface.
