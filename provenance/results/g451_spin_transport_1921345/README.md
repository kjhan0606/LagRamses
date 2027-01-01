# G451 gas angular momentum at the change of hydro solver

Grammar [job 1921345](registration.txt) was pending at registration.
The preceding test-only scheduling estimate created no job. The
[three synthetic tests](tests.txt) passed. We have no measurement
of the numerical effect from this job yet.

The [last verified pair](../g451_pair_update_1890162/report.json)
at redshift 48.982113 has no stars or sinks in either simulation.
The [QUMOND run](../g451_llf_pass_1910324/) subsequently required a
change of flux solver and velocity reconstruction. The first
[ΛCDM integration to redshift 39](../g451_z39_validation_1910324/)
also failed its internal energy check. We need to know whether the
change itself alters the contrast in gas angular momentum.

The [diagnostic](../../tools/g451_spin_transport.py) uses a different
density maximum for each model within the intersection of the two
registered masks. The tagged QUMOND peak falls outside this region.
The centres need not trace the same gas. Each aperture stays fixed
across the four methods applied to a given snapshot. A measurement
requires a complete level 12 stencil for every cell in the sphere.
The five proper radii are 0.5, 1, 2, 4 and 8 kpc. The calculation
subtracts the gas centroid and bulk velocity at each state.

At each of two time steps, compare LLF with and without the
sound-speed limiter, then compare LLF and HLLC with minmod
reconstruction. First-order LLF supplies a further control. The
reported contrast is the QUMOND spin magnitude minus the ΛCDM
spin magnitude in kpc km/s. The difference between the limited LLF
and original HLLC contrasts isolates their combined effect on this
single update. Cases with nonpositive thermal energy have no
corresponding spin increment.

The job links the flux kernel from each high-resolution pilot to
the same probe and reads the existing lower-resolution gas fields.
It omits gravity, expansion, cooling, feedback and refinement
boundaries. It cannot determine cumulative angular momentum loss,
orbital support or a galaxy rotation curve. No simulation or new
snapshot is requested. The expected report is
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_spin_transport_1921345/comparison.json`.
