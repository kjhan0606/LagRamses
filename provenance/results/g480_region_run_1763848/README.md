# Marked gas at one eighth of the reference expansion step

Grammar 1763848 ran for 1 h 32 min 03 s at e2453b30. The effective configuration was /gpfs/kjhan/RAR_QUMOND/runs/g480_region_run_1763848/zoom/effective.nml. This short early gas evolution used 32 coarse steps and 128 fine steps with no snapshot or backup dumps.

At a = 0.015073408 the [marked region](zoom/region.csv) has mass fraction 0.001382429, mean T/μ of 68.130 K and standard deviation 5.257 K. The continuous tracer gives 68.133 K. Whole-box mean and standard deviation are 78.033 and 19.136 K. The [pressure ledger](zoom/pressure_summary.csv) records 4865 corrected cell visits, all on level 8, with no nonpositive values after correction. These diagnostics precede galaxy formation. The dispersion remains sensitive to the step size.

Verify retained files with `sha256sum -c --ignore-missing artifacts.sha256 inputs.sha256`.
