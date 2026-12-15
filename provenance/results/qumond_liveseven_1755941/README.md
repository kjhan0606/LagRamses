# Live QUMOND synthetic counterflow at L7

Grammar 1755941 used runner 4d78034 and the same compiled d8827b5
binary as the [L5 and L6 cases](../qumond_livepad_1755533/README.md).
The sole change to the effective L6 configuration was the additional
GRAFIC input at L7. The L6 refinement mask selects indices 28 through
39 on each axis, giving 1728 L7 grids and 24704 leaves overall. L6
and L7 copy L5 gas values without adding independent small-scale modes.

This fixed hierarchy evolves baryons in a periodic 16 Mpc box starting
at z=49. Gravity uses the serial composite QUMOND solver. The eight
synchronized steps include cooling, stellar formation and returns,
enrichment and the native black hole and AGN modules. The fixed IC
mask disables further refinement. The L10 cap sets sampling scales.
No dust, radiative transfer or CDM was used. The imposed gas streams
and star formation settings are synthetic tests.

The effective file is
/gpfs/kjhan/RAR_QUMOND/runs/qumond_l7_from_1755533/l7/seed/effective.nml.
One future output (aout 1.1, tout 1e100) and periodic intervals of
one billion steps leave zero scheduled snapshots and backups in this
run. The runner checked for unintended dumps and diagnostic errors.
The input and table manifests refer to the retained GPFS run tree.
This execution check alone does not establish convergence.
