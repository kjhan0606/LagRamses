# First two gas updates on a 128 cubed base grid

The two-step QUMOND calculation completed on 2326528 leaves. Replaying the original summation order reproduces the logged mass and internal energy on each level at both epochs. The largest relative mass drift on the common 16 cubed analysis grid was 1.11e-16. The relative Poisson residual stayed below 1e-9 and the minimum temperature divided by the mean molecular weight stayed above 33.8 K. [Audit](gate/audit.json) and [accounting](accounting.psv) give the measured values.

## Inputs and scope

Grammar 1760865 built the 128/256 diagnostic on the same solver revision 8e0319ab as the [64 cubed experiment](../paired_fft_1760827/). The five changed lines in [the incremental patch](build/increment.patch) handle levels 7 and 8 and volume weights for diagnostic output. The two gravity objects matched byte for byte. The initial modes in the periodic 25 comoving Mpc/h cube use the same redshift 49 normalization, power and phases with cutoff 15. The four 128 cubed density and velocity files agree byte for byte with level 7 of the earlier run. The new refinement map resolves the central quarter of each axis at level 8. The 256 cubed initial fields follow from the original signed transfer coefficients, with checks against direct block averages. This is an adiabatic gas diagnostic with a shared baryon-only background.

## Summation check

Grammar 1760878 completed both gas updates. Its postprocessing check failed at the level 7 initial mass. Summing the 2064384 densities in the order written by Fortran gave 0.984376991977522 after volume weighting, identical to the logged value. Compensated summation gave 0.9843769919800421. The relative difference of 2.56e-12 exceeded the 2e-12 tolerance for the sorted sum. The [initial error](gate/initial_check.err) and [original job](original/job.sbatch) are preserved.

Grammar 1760889 read the same records without running a second simulation. The analysis checks the ordered sum against each log at 6e-15 relative tolerance and verifies the binary64 forward error bound for positive terms. It checks the independently sorted sum against the compensated reference at the original 2e-12 tolerance. At initialization the compensated total mass was 0.999999999999995, consistent with 0.9999999999999951 from volume restriction. Both endpoint thermal minima and maxima must also pass the original check. All eight ordered sums reproduced their logged values. Peak resident memory of the simulation step was 3964076 KiB. There were no snapshots or backups.

## Follow-up calculation

The [launch record](launch.txt) lists the unchanged physical settings in the new directory. The Newtonian gas and QUMOND runs were submitted as 1760893 and 1760894, with comparison 1760898 dependent on both successful exits. The [analysis](planned/paired_fft128_compare.py) compares initial fields, final fields, growth and QUMOND minus Newtonian contrasts on a common 32 cubed analysis grid. The two-step test alone cannot measure the 68-step resolution change. No claim of convergence, a galaxy RAR or a comparison with live cold dark matter follows from this check.

Run `sha256sum -c archive.sha256` here for the packaged files. The remaining manifests refer to the original directories on Grammar. Preserve the raw records until the three-mesh analysis is complete.
