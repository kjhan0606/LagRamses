# Group 480 two-fluid initialization at z = 99

The actual file /gpfs/kjhan/RAR_QUMOND/runs/g480_hread_1762979/effective.nml matched the [preflight](../g480_hread_1762932/effective.nml) byte for byte. Grammar 1762979 used eight MPI ranks at 906efccc with diagnostic solver cf884fa6. It checked the [matched sites](../g480_epoch_1762975/README.md) and earlier [raw realization](../g480_reaudit_1762967/README.md). Only the redshift label differs between the two decks. The scale factor comes from the GRAFIC header.

The [reader diagnostic](reader.json) uses the last initialization pass on each level and tests the gas floor on actual AMR leaves. Compare [z = 49](../g480_hread_1762980/README.md) on the same initial hierarchy. The solver uses FFTW on L8 and multigrid on refined levels. The deck has no star formation, enrichment, radiation or thermal source terms. This nstepmax = 0 check includes initial substeps. Its outputs cannot establish a late-time galaxy prediction.

The reader finished in 4 min 26 s. The scale factor was 0.01. All four leaf counts match the z = 49 reader, with 30,465,513 leaves and as many CDM particles. The earlier start eliminated all 65 floor corrections and the associated 91,181 solar masses added at z = 49. There were no nonfinite gas densities, solver failures or unexpected dumps. The minimum active density at L11 was 0.0834536 in code units against a floor of 0.0156513.

Use z = 99 for the Group 480 L12 two-fluid pilot. This decision addresses initial density clipping and the measured displacement and shear. The L12 hierarchy needs a new reader check and no late-time convergence follows from these two initializations.

Verify retained records with `sha256sum -c --ignore-missing inputs.sha256 artifacts.sha256`.
