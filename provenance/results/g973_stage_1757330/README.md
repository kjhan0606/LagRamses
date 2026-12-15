# First hydrodynamic update of Group 973

Grammar staging job 1757330 at 116e8c37 completed the checks on [IC job 1757119](../g973_ic_1757119/README.md). The [actual file](zoom/effective.nml) is /gpfs/kjhan/RAR_QUMOND/runs/lcdm_g973_start_1757330/zoom/effective.nml. The first-step runner checks its complete staged manifest, all 60 source files, the links and the new scalar fields before MPI. The source directory is read only for these checks.

## Purpose and limits

This is a two-fluid ΛCDM reader and initial-step test at z = 99. It uses the isolated CPU build 1752438 from 56bc54a and the stellar tables checked against [1752536](../lcdm_g434_stellar_start_1752536/launch.md). The replay of that first update recovered 75,559,226 particles. A one-particle mismatch, an MG failure, a negative-energy warning and a stellar birth each stopped the parser in tests. Group 973 must independently match its own initial mesh and rank counts to its synchronized CDM inventory. Its particle count in a recovered halo remains unknown.

L8–12 use the extended GRAFIC headers. An additional L13 is available to the adaptive solver. The birth selector requires at least one adaptive level above the last input. The mass cut lies between the L12 and L11 CDM particle masses. Check the initial mesh, FFTW base solution, MG convergence within 100 iterations, positivity, composition, gas mass interval, proper-time subcycles and cooling energy at L8. No production run follows automatically. A single synchronized boundary cannot measure time drift or resolve the [late Group 434 failure](../g434_negative12_1755425/README.md).

Initial X, Y and Z are 0.76, 0.24 and 0. The mask uses passive input 13, hydro slot 18. The ideal gas has gamma 5/3, pressure_fix on and no Jeans floor. The test enables equilibrium cooling and heating, metal tracking and channel-resolved stellar feedback. No births are expected before collapse. Sinks, AGN, dust, ray tracing and nonequilibrium chemistry are disabled for this short experiment.

## Resources and output

Eight MPI ranks share 192 GiB for at most one hour. The comparable larger Group 434 region used about 8.5 GB maximum per rank in its first step. The capacities are 40 million grids and 256 million particles in total. Staging reserves 2 GiB. Free space was 191,653,704,892,416 bytes. The binary has the step-zero periodic dump guard. The stop setting is nstepmax = 0. The single dummy output at a = 1.1 (z ≈ −0.091), tout = 1e100 and both periodic clocks at 1,000,000,000 give zero planned dumps, backups and dump bytes. No output redshift is requested within the test. Reject any dump directory or HDF5 snapshot.

[Staging checks](preflight.json) · [Output policy](output_policy.txt) · [Runner](../../tools/g973_start.sbatch)
