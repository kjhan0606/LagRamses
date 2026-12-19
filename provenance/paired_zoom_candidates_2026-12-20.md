# Calibrated zoom candidates and restart scope

## Keep the first zoom and prepare the second pair

The [fixed apertures](results/peak_reference_aperture_evolution_1790291/)
show gas accumulation at l_PP in both parents by z = 48.98. The
[radial profiles](results/peak_parent_shell_time_1790346/profiles.pdf)
show why we also selected q_PP for an initial-condition calculation.
The central excess above the first shell ranks at the 94th percentile
in QUMOND and the 98th in ΛCDM at q_PP. At l_PP the corresponding
percentiles are 62 and 99.5. The pilot time-step test preserves the
ordering. Neither location is an established galaxy progenitor.

Grammar 1790373 uses b5b6c611 and the lagMUSIC binary whose digest begins
841e891a916d. Its directory is
`/gpfs/kjhan/RAR_QUMOND/initial_conditions/peak_qpp_zoom_1790373`.
The 100 Mpc/h box starts at redshift 99. L8 comes from the shared white
noise of 1781020. The two models use the same six fine seeds, 20261154
through 20261159, at q_PP. The first two follow the earlier L10 pilot
1775420. Short waves differ from the distant l_PP patch by design.
The two branches use different density and velocity transfer functions.
The QUMOND seed is a baryon-only GR calculation on a Λ background.
The run makes GRAFIC files with a 32 GiB budget. It launches no RAMSES
evolution and writes no HDF5 snapshots or backups.

Check for PAIRED_QPP_L14_VERIFIED and verify the input, product and
artifact manifests. Inspect the actual coordinate shift in summary.json.
The original cell is (244,168,81). Do not reuse the first zoom's translated
centre. Inspect the parent discrepancy in comparison.json and the displaced
particle and interpolation support in clearance.json. The 8,650,752
possible L14 CDM tracers in the inner region are an initial coverage test.
The number of particles bound to any future galaxy remains unknown.

Grammar 1790387 depends on successful completion of 1790373. It uses
708ff817 to stage the primordial chemistry, refinement tracer and common
target mask under
`/gpfs/kjhan/RAR_QUMOND/initial_conditions/peak_qpp_fields_1790387`.
The job links the density, velocity and displacement files in place. It
has a 6 GiB budget for extra fields and diagnostics. QUMOND uses separate
fields for the refinement level and target selection. The script checks
each target plane against the ΛCDM selection. No hydro run is scheduled
at q_PP by this dependency.

## Restart with sequential black hole creation

The running l_PP chain from 1789254 uses source mode 63. Its ΛCDM
counterpart 1782492 waits for the measured step-160 scale factor.
The [existing dependencies](peak_segment_recovery_2026-12-19.md) remain
unchanged. Neither configuration has been repointed at the second site.

Grammar 1790266 tests a separate mode-127 checkpoint from 1782687 with
the reader from 1782859 (c457998a) using 16 ranks and one thread per rank.
The effective file is
`/gpfs/kjhan/RAR_QUMOND/runs/peak_sequential_cloud_resume_1790266/effective.nml`.
Only the restart index, input format and periodic output interval change.
The single dummy epoch is a = 1.1, tout = 1e100, foutput = fbackup = 1e9.
No new dump is scheduled. The diagnostic budget is 2 GiB and 159 TiB
was free at submission. Both cloud widths are 0.0001220703125 of the
comoving box. The original rank logs, empty particle and sink counts,
checkpoint digest and literal width declarations must agree before the
legacy import. The writer and reader both use mode 127.

The namelist enables metal enrichment, cooling, heating, stellar feedback
and AGN feedback. It disables dust and radiation transport. This single
step tests the restore of a pre-stellar state, the clock, force RMS,
inventory and solver residuals. Read the final manifest and summary
before using the result. [The single step passed](results/peak_sequential_cloud_resume_1790266/)
on grammar004 in 21 min 27 s. The test does not verify feedback after actual
births, evolution to a disc, or an interchange of source modes.
