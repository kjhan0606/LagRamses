# Live CDM and QUMOND mesh comparison at z near 49

Grammar 1781801 used the same 19-field executable from 1781639 as the
QUMOND gas fixture 1781723. It copied the baryonic GRAFIC fields,
changed the header to Omega_m=0.315 and Omega_Lambda=0.685, and added
512 CDM particles. The test takes the longitudinal displacement from
the gas contrast with a Fourier gradient and uses an approximate
growing velocity. This construction tests the code with a common
wave. Production needs model-specific density and velocity transfers.

Attempt 1781762 rejected a vanishing transverse displacement before
launch. The corrected vector test passed in 1781769. The refined run
then hit the cooling iteration limit at a=0.02721 after three steps.
The failed run and its outputs remain separate. In 1781801 the
fractional expansion limit was 0.000084 for both runs. Four steps
finished with cooling active. The snapshots taken at step three used
2.4 and 3.6 MiB including auxiliary files. There were no backups.
This small-step result leaves the large-step cooling failure unresolved.

Grammar 1781822 checked the HDF5 leaf addresses at a=0.02000505424
against the QUMOND publication at a=0.02000503899. All 5979 refined
run addresses match. All 512 control addresses match too. Each
sampled cylinder has 99360 hits at the expected level, including the
two seams. CDM and gas masses sum to unity within floating point error.
The independent QUMOND mesh audit is in ../peak_disc_coverage_1781729.

## Force accuracy remains open

The initial L4 grid count is 136. At step two the count reaches 509
at L4 and 272 at L5. At this transition the reported epot changes
from -8.72e-7 to -1.44e-6 while ekin changes from 5.39e-7 to 5.38e-7.
The change in epot dominates the econs jump to -0.346. The control
has stable epot of -8.69e-7 and econs of -0.00086 at step two.

The compiled patch/cuRamses/force_fine.kjhan.f90 sums squared force
on current leaves with a negative volume weight. The econs ratio in
patch/cuRamses/update_time.f90 uses this sum and an expansion correction.
Changing the sampling scale changes this estimator. This ratio alone
cannot establish a fractional physical energy loss. Isolate particle
sampling and the mesh transition by comparing fixed-epoch forces with
a smooth source and progressively finer particle loads before using
the rotation curves. No claim about relative galaxy dynamics follows.
