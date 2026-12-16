# Independent QUMOND parent-grid target selection

Grammar job 1766826 passed a two-step fresh integration on the same
periodic level-8 GRAFIC fields used by the Group 434 baryon-only
QUMOND zoom. The run used the previous 16-rank distributed FFT
executable with the same cosmological background and primordial
gas fields. It used an empty declared L9 slot and mass refinement
disabled. The actual mesh remained 16,777,216 leaves, with no
reference to the Group 434 mask in the evolution. Stellar
channels, metal enrichment and cooling are enabled. The composite
Bondi guard excludes the coarse parent sampling radius at the
initial scale factor. The parent selection therefore has sinks
and AGN disabled. The high-resolution zoom production preparation
retains the full source physics requirement.

The two steps advance from a=0.01 to a=0.0100378824 with
a synchronized supercomoving interval of 0.085. The maximum
recorded relative Poisson residual is 1.16e-12. The box gas mass
is 1.0000000242608 in code units, and the stellar and sink
inventories are zero. The calculation took 50.569 s and wrote
no snapshots or backups. The Slurm maximum RSS was 1,949,728
KiB for the step's recorded maximum task. All archived input
and artifact checksums passed in the original run directory.
The local archive includes the summary, timing and effective
namelist.

Initial attempts 1766814, 1766818 and 1766822 stopped before
a physical step due to the zoom tracer/regrid guard, the
Bondi aperture guard, and the stage-history requirement for
a declared additional level, respectively. Revision c2423a83
removes the incompatible tracer and sink modes and provides
the unused additional level. The production zoom controls
use their existing fine grids independently.

Grammar job 1766830 uses the verified gate revision for the
same parent history through the first aexp >= 0.020 (z≈49).
The requested resources are 16 CPU ranks, 80 GiB and 8 h.
The matter-era supercomoving-time estimate gives 311 steps
at the 0.085 cap, about 2.2 hours at the gate's measured rate.
The cap of 600 steps and 8 h accommodates additional time
or CFL changes. The effective namelist will use noutput=1,
aout=0.020, tout=1e100 and foutput=fbackup=1e9. It should
write one HDF5 snapshot estimated at 4–6 GiB (8 GiB cap)
and zero backups. The verified gate recorded 185.29 TB
available.

The job's post-processing identifies density maxima at Gaussian
smoothing widths of one, two and four parent cells and compares
them with the original LCDM-selected refinement mask. The
reported centroid candidates describe early gas overdensities
on the parent mesh, not identified galaxy haloes. A zoom
selection at a later epoch must check their persistence and
the convergence of the candidate collapse histories.
