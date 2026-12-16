# Group 480 thermal test with eight subdivisions

Grammar 1763846 at e2453b30 verified the [effective configuration](zoom/effective.nml). Only nstepmax and aexp_step_limit changed relative to the [quarter trial](../g480_quarter_1763623/zoom/effective.nml). The limit is 2(1−0.95^(1/8)) = 0.01278230191. The 32 steps finish before the first scheduled redistribution at step 40. The [previous comparison](../g480_temp_1763628/README.md) retained a 3.983 K difference at the fourth epoch. This test checks whether the change continues to shrink and whether the dispersion follows the same trend.

Grammar 1763848 will compare /gpfs/kjhan/RAR_QUMOND/runs/g480_region_run_1763848/zoom/effective.nml with the preflight at /gpfs/kjhan/RAR_QUMOND/runs/g480_region_run_1763846/zoom/effective.nml. The [regional binary](../g480_region_1763735/README.md) is unchanged. There is no earlier 32-step realization at this setting. The audit checks the mean energy against synchronized leaf records, the inventory and mass closure, and all 16 expansion factors shared with 1763624. It allows different adaptive grids.

The z=99 L8–11 initial state uses an adaptive L12 ceiling, FFTW base gravity and abort on multigrid nonconvergence, HLLC, proper-time cooling and heating, and stellar channels with no births expected. Sinks, AGN, dust and radiation transport are off. The trial requests eight Grammar ranks with 192 GiB for up to three hours. The sole output at a=1.1 lies outside this trial, with tout=1e100 and foutput=fbackup=1e9. Expected dump and backup bytes are zero. Diagnostic allowance is 256 MiB with 190,119,847,919,616 bytes free at preflight.

After 1763748 and 1763848, [job 1763849](../../tools/g480_four.py) must reproduce the prior three-way table before reporting the next comparison. It covers the four shared endpoints at all resolutions and 16 shared endpoints at the two finest resolutions. The comparison tracks changes in marked mass fraction, clumping, T/μ mean and dispersion. No single endpoint suffices to establish convergence.

Verify with `sha256sum -c artifacts.sha256`.
