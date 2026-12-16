# Marked gas at one quarter of the reference expansion step

Grammar 1763747 ran 16 coarse steps (64 fine) in 45 min 34 s at 65b7d5a6. The effective file was /gpfs/kjhan/RAR_QUMOND/runs/g480_region_run_1763747/zoom/effective.nml. The runner checked the input files, evolution diagnostics and absence of output and backup dumps. This short gas calculation stops before galaxy formation.

At a = 0.01507341, the [marked region](zoom/region.csv) has a mass fraction of 0.001382421. Its mass-weighted T/μ has mean 68.926 K and standard deviation 8.972 K. The continuous tracer mean is 68.929 K. The corresponding whole-box mean and standard deviation are 79.310 and 29.618 K.

The [half-step](../g480_region_run_1763746/README.md) marked mean was 70.551 K with dispersion 16.437 K. The dispersion still changes by roughly 45 percent, despite a much smaller fractional change in the mean. Check the next halving before extending the integration. At this epoch the gas cannot test stellar feedback or halo cores.

Verify retained files with `sha256sum -c --ignore-missing artifacts.sha256 inputs.sha256`.
