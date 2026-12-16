# Group 480 two-fluid initialization at z = 49

Grammar 1762980 completed in 4 min 16 s on eight ranks at 906efccc with diagnostic solver cf884fa6. The actual configuration /gpfs/kjhan/RAR_QUMOND/runs/g480_hread_1762980/effective.nml matched the [prepared deck](../g480_hread_1762839/effective.nml) byte for byte. The solver confirmed the baryon density parameter and a = 0.02, used FFTW on L8 and completed with no fine multigrid failure or nonfinite density. The runtime output guard found no snapshot, backup or HDF5 file. The nstepmax = 0 reader includes initial substeps. It does not establish hydro evolution accuracy.

The [diagnostic](reader.json) uses only the final initialization pass on each level. The leaf volumes fill the box and the 30,465,513 leaves match the CDM particle count. All 65 floored leaves occur among the 12,923,168 L11 leaves. Five have nonpositive density before the floor and 60 have positive density below 10 percent of the cosmic gas mean. The correction adds 91,181.34 solar masses across the box. This is the integrated correction, below the 411,895.43 solar mass bound obtained by assigning the level minimum to every affected leaf.

The [raw mask](../g480_reaudit_1762966/summary.csv) instead marks 11,883,392 L11 cells with 62 below threshold. Its traced subset has four. These are distinct selections. Aggregate reader counts alone cannot locate the extra affected sites or assign the full correction to the target. Compare an earlier start with the same hierarchy before choosing production inputs.

Verify small files with `sha256sum -c --ignore-missing inputs.sha256 artifacts.sha256`. The full solver and log remain on Grammar.
