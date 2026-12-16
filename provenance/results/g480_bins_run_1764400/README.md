# Group 480 thermal distribution at the reference step

Grammar 1764400 at 308ea3b1 used the [diagnostic build](../g480_bins_1764379/README.md) and /gpfs/kjhan/RAR_QUMOND/runs/g480_bins_run_1764400/zoom/effective.nml. The four synchronized endpoints reproduce the [earlier run](../g480_region_run_1763743/README.md) within the replay checks. The script rejected output and backup dumps. No galaxy formation inference is possible at these epochs.

The [histogram](zoom/bins.csv) records disjoint populations by refinement and quarter octave of specific internal energy. The temperature variable is T/μ in K. [Within-level and between-level contributions](zoom/levels.csv) are normalized to the variance of the corresponding tracer population. [Tail bounds](zoom/tails.csv) take the sum over fully included bins as the lower bound and include overlapping bins for the upper bound. Thresholds are multiples of the region mean at each epoch. Only ratio 0.5 selects a cold tail.

All marked leaves are on level 11 at all four endpoints. At the final endpoint the region contains 11,892,496 leaves with mean 74.434 K and dispersion 29.365 K. A mixture of different level means contributes no marked variance. This does not exclude effects of interfaces or time subcycling within the level.

Gas below half the marked mean carries 6.70–8.31 percent of the marked mass and 28.19–31.07 percent of its variance. Gas above twice the mean carries 1.82–4.79 percent of mass and 21.77–36.20 percent of variance. The two tails together explain about 50–67 percent. Gas hotter than four times the mean contributes at most 0.262 percent of variance. These bounds concern the reference step alone. Compare matched epochs with shorter steps before attributing the changes to heating, cooling or the hydro scheme.

Verify retained files with `sha256sum -c --ignore-missing artifacts.sha256 inputs.sha256`.
