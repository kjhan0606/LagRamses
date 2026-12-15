# NGC 1744 photometric sensitivity before opening velocities

Grammar 1751511 completed on grammar007 in 310 s. The step reached
2,022,392 KiB RSS. The [sweep](../../tools/ngc1744_sky.sbatch) used
5c50e340811cc9a6f196c3ab52d4a3608aebf4fe, light 1751170, gas 1751472,
and the same mass conversion, heights, and nominal NFW assignment as
[the centre test](../ngc1744_centres_1751479/README.md).
The 24 stellar maps combine four centre and normalization choices,
two fills, and three common sky offsets. The two stellar representations
use the same H I light. None of the maps provides an independent galaxy.

## Conditional predictions

The [unrestricted comparison](products/los_margin.json) retained three
triplets for resolved stars and five for the circular stellar map.
The linear contrast of beam-smoothed velocity sums permits different
stellar choices for QUMOND and the nominal NFW control, giving 576
pairs per representation. The minimum gaps were 0.17865 and 0.33249
km s⁻¹. The midpoint thresholds were 0.26620 and 0.43581 km s⁻¹.
The [empirical RAR](products/los_empirical.json) crossed to the QUMOND
side in 22 and 24 of the 24 settings. The [plot](../../tools/plot_ngc1744_scores.py)
uses the original QUMOND versus nominal NFW weights throughout.

At the original thresholds all 216 sampled [haloes](products/los_halos.json)
per family and representation stayed on the NFW side. For resolved
stars the sufficient per-sample limits including [H I mixtures](products/los_tracer_mixtures.json)
were 0.06120 km s⁻¹ for NFW and 0.05715 km s⁻¹ for DC14. For circular
stars the limits were 0.14261 and 0.15984 km s⁻¹. The halo tests use
a finite set of prescriptions at fixed baryons. The limits are
deterministic sensitivity estimates under cold circular motion.

The [matched test](products/los_equal_gbar.json) retained no triplets
at 0.03 or 0.05 dex for either stellar representation. At least one
nonpositive inward baryon acceleration across the maps and both frames
invalidated all nine resolved triplets and six circular triplets.
The remaining three circular triplets exceeded both tolerances.
The unrestricted results cannot test gravity at matched baryonic
acceleration. No measured velocity field or spectral cube entered
the analysis.

All original artifacts passed the manifest check. Run
`sha256sum -c --ignore-missing artifacts.sha256` here for the archived
subset. Mass maps, force planes, and ancillary tables remain on Grammar.
