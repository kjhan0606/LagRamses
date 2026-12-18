# Partition of gravity on a common base mesh

Grammar 1781957 read the two archived HDF5 snapshots from
`peak_disc_cdm_1781801`, with 512 CDM particles and identical initial
conditions. The analysis created no simulation output or snapshots.
Both outputs have scale factor 0.020005054241345938. The unrefined
case has 512 leaves and the refined case 5,979 leaves. Both cover
unit volume. This is a small synthetic test, not an evolved galaxy.

Each leaf force was volume-averaged onto its L3 parent cell. The
analysis verified full coverage of every parent cell and the identity
`sum(V*|g|^2) = sum(Vparent*|mean(g)|^2) + sum(V*|g-mean(g)|^2)`.
The unrefined and refined integrated squared forces are respectively
1.64213420e-8 and 2.72167620e-8 in code units. The increase is
1.07954200e-8. Of that increase, 83.52% is from within-parent force
variance and 16.48% is from the change in the squared parent mean.
These are signed contributions to the difference, not fractions of
a physical energy loss.

The L2 norm of the change in parent-averaged acceleration is 26.27%
of the unrefined acceleration norm. The corresponding value for
Fourier modes with `1 <= |kL/(2*pi)| < 2` is 9.50%. A higher-band
relative number is in `summary.json` but is sensitive to the small
reference norm. The force-energy estimator reconstructed from the
snapshot differs from `epot_tot_old` in each header by 0.00842% of
the saved magnitude. The estimator uses the LCDM Poisson factor
`1.5*Omega_m*a`, with the run's other gravity modifications disabled.

The fields come from separate evolved runs, not an identical fixed
source before and after regridding. The force difference therefore
cannot be assigned entirely to refinement. The analysis does not
bound force error, establish energy loss, or demonstrate convergence.
The independent sampling study in `../peak_disc_load_check_1781946/`
shows that 512 particles strongly undersample the refined mesh. A
fixed-source comparison is still needed to separate particle sampling
and mesh-transition effects. The initial submission 1781949 used an
incorrect commit identifier and failed before analysis. It produced
no simulation data. The corrected job is 1781957.
