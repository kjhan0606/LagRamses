# G451 gas kinematics at redshift 39

Grammar job 1913386 read the verified QUMOND checkpoint from
[1910324](../g451_z39_validation_1910324/). It found no stars, stellar
births, or sinks. The traced gas had peak hydrogen number density
0.01224 cm⁻³. Under the star formation prescription,
the peak density was 0.50 per cent of the density threshold. The gas
measurements cover the traced region and three gas density peaks in
the same snapshot.

The [ring measurements](result.json) span 0.25–8 proper kpc about
each peak. At the traced peak the largest magnitude of the
density-weighted mean azimuthal velocity was 0.00212 km/s at
8 proper kpc. Across all three centres, the mean azimuthal speed in
rings that met the spatial resolution cut was at most 1.84 per cent
of the larger of the radial rms speed and azimuthal velocity
dispersion. None of the sampled rings met both the resolution and
azimuthal streaming cuts. The traced peak at redshift 48.98211
also had no such interval. The velocities describe gas flow before
disc formation.

## Thermal state of the earlier ΛCDM calculation

The original HLLC integration, 1804895, reported 1,178 negative
internal-energy diagnostics at level 8. Their cell counts sum to
6,922 visits. The largest recorded magnitude of negative internal
energy divided by kinetic energy was 7.88 × 10⁻⁵. At the
saved endpoint all 52,521,400 gas leaves had positive raw thermal
energy. The original integration failed the validation during its
time updates. The [LLF repeat](../g451_llf32_restart_1913181/) is
the admitted route to a common redshift-39 output.

## Cost of the next QUMOND interval

The [forecast](q_z29_budget.json) applies the registered
continuation code to the verified redshift-39 QUMOND log and
[accounting](q_parent_accounting.psv). The last four and twelve
complete updates project about 180 steps and 7.1–7.2 hours on
64 MPI ranks to redshift 29. The measured peak was 2.89 GiB per
rank, within the planned 6 GiB request. This estimate excludes
queue time. The registered controller sizes the pair once the
ΛCDM output passes validation.

The initial parallel analysis, 1913346, failed when it tried to
return a locally defined default factory between workers. The
rerun returned a plain mapping and verified both analyses in
34 seconds. We cancelled the held single-core duplicate 1912983.
The [Slurm accounting](slurm.psv) records these outcomes. Neither
analysis wrote a snapshot or backup.
