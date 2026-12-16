# Signed Group 434 baryon seed before nested generation

Grammar job 1762920 verifies the redshift 99 baryon fields on the
256 cubed parent grid before generating the L8–L12 zoom. The test
reconstructs the four GRAFIC fields from the same saved L8 white
noise. The signed Fourier residual divided by the reference RMS is
at most 2.77 × 10⁻⁸ across the density and three velocity components.
The comparison excludes the zero mode and the Nyquist planes.

The one-fluid lagMUSIC writer uses equal matter and baryon density
parameters. It puts the total density in ic_deltab and the total
peculiar velocities in ic_velb. The zoom configuration writes the
existing refinement mask and produces no CDM position or velocity
files. It loads each of the five original Group 434 noise caches
for both the density and velocity passes.

The transfer table uses the finer, tighter baryon-only GR solution
from [job 1758428](../qumond_z99_initial_1758428/README.md). We retain
the CAMB sign for the synchronous baryon density and the Newtonian
velocity divergence. The velocity conversion to peculiar km/s
uses the CAMB value of aH/h at the starting redshift. The target
factor is 241.915681747 km/s per Mpc/h. The existing ΛCDM run used
the lagMUSIC factor recorded in normalization.json. The density
power normalization matches its effective value of 3.02318319258 × 10⁻¹¹.
The earlier, less precise normalization check failed before any zoom
output because the GSL and SciPy integration of the velocity growth
factor differed by about 9 × 10⁻¹¹ in relative terms. The signed-field
comparison verifies the resulting velocity amplitude directly.

The transfer spans every discrete mode used by the nested FFTs.
The table extends to 951.20 h/Mpc and the level-12 corner is
891.52 h/Mpc. Relative differences between transfer tables are
large at the highest frequencies, where the integrated initial
variance is small. The archived results describe a diagnostic seed
for a phenomenological QUMOND evolution. An interpretation of
collapse on the smallest scales will require a repeat with a
different high-frequency treatment and a check of the gauge approximation.

The file jobs.psv records the time of this audit. The zoom generator
was running at that time. The full-volume QUMOND gas test, Grammar
1762928, is conditional on successful nested geometry, mask and density
checks in 1762920. This archive establishes the parent-grid comparison.
The two jobs do not save simulation snapshots or backups.
