# Proper radial velocities in the G451 stellar-frame comparison

The annular rotation criterion now uses the proper radial RMS in
each model's stellar frame. The code adds (H(a)R) to the mean
radial peculiar velocity and preserves the sampled radial variance.
The azimuthal speed must exceed both the proper radial RMS and the
azimuthal dispersion. The spatial and force criteria also apply.
Gas-peak profiles use the same convention. The mock line-of-sight
fit uses the same expansion rate. The momentum budget labels its
radial transport in the peculiar frame used by the simulation.

Grammar accepted six replacement analysis jobs at 12:52 KST on
1 January 2027. The new (z=71) planner 1917849 waits for both
first-output writers, 1915476 and 1915477. Registrations 1917850
through 1917853 connect the corresponding L12 and L13 epochs.
Job 1917854 follows the first usable projected RAR and its
resolution control. The batch scripts match revision
`4252d38d676939d91238c14c755574d2568325ae`. [Scheduler receipt](slurm.psv).

The matched comparisons and successor projections use the staged
revision's velocity convention. The restart scripts verify their
executables and checkpoint parents against the existing release
manifests. The preserved submission commands, preflight records,
and copies of the Slurm scripts are under
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_l13_rar_velocity_4252d38d6769`.

Ninety-one analysis and planner tests passed. A rotating mock
with stronger proper radial expansion failed the annular selection.
A second mock recovered its rotation and zero line-of-sight radial
harmonic when the peculiar inflow balanced the expansion. The
archived forward-controller fixture also passed, including writer
checks, the first-birth checks, and simulated dependencies through
the redshift-4 registration. Its 32-rank stellar table was derived
from the preserved source table and verified against the recorded
32-rank digest. The native hydrodynamic outputs are pending.
