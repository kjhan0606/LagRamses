# Two independent gas tracers for the initial zoom

Grammar 1776473 compiled revision afa41619 with NVAR=19. The earlier
18-field build 1776452 used e50c782e. Both passed the wide-key probe
and the fixed-epoch gravity checks with and without FFT preconditioning.
The 19-field job also ran the two birth selection fixtures. These cover
the strict 0.5 threshold, the minimum level and the two scalar densities
during accretion and jet loading. They do not measure galaxy formation.

For a baryon-only composite run with stellar PIC and adaptive regridding,
enable rar_composite_birth, set rar_birth_level to the finest initial
level or higher and set rar_birth_cut to 0.5. Use RAR_QUMOND_ZOOM_TRACER=1.
Slot 18 reads ic_pvar_00013 (the initial level divided by 128).
Slot 19 reads ic_pvar_00014 (the binary MUSIC target mask). The mask
must match the LCDM target on the same mesh. Mixing can change the two
mass fractions independently. The gas density and temperature criteria
still apply. The Newtonian baryon control uses the same layout.

Job 1776485 tests the full L14 QUMOND reader and first step. Checkpoint
round trips and source creation in a live galaxy require separate tests.
The compact archives use artifacts.sha256 locally and grammar.sha256 for
the full builds under /gpfs/kjhan/RAR_QUMOND/builds.
