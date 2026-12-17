# DDO 52 radial-flow stress test specified before execution

## Decision

Paper I's DDO 52 mock comparisons used a radial velocity of zero. Evaluate whether the fixed-angle, full-ring recovery and the opposing-sector recovery remain stable when a simple radial flow is added. The calculation is an exploratory pipeline stress test, not an independent sample, a measured DDO 52 flow, a kinematically self-consistent galaxy, or a revised calibration of the published frozen classifier.

## Inputs and interventions

Use the existing generator and four-model fitting workflow at revision `3d0f853d39ba110a100700791644162a1cc566f8`, and reuse development seed 521501 from `../ddo52_field_pair_1764782`. The seed is excluded from the 19 calibration and 36 held-out noise realizations in `../../ddo52_natural_split.json`. Use `natural`, response 1, outer cutoff 234 arcsec, a constant 8 km/s dispersion, the same smooth cored exponential surface brightness, beam, correlated noise draw, and fixed fitted geometry. The QUMOND, NFW plus baryons, local-vector and smooth-force models share each noise draw and intervention.

Set the radial streaming profile to `v_R(R)=v_R,outer min(R/36 arcsec,1)` with `v_R,outer=-5` and `+5 km/s`, retaining the already archived zero-flow run as baseline. The signs denote inward and outward flow under the code's projection convention. The values are illustrative stress amplitudes and are not fitted to observed DDO 52 motions. The injection holds the adopted azimuthal velocity and gas distribution fixed and does not solve hydrodynamic equilibrium. Source forces and known pressure terms remain unchanged.

## Prespecified comparisons

For each amplitude and each model, record whether all rings and pressure recovery are valid. Compare the fixed 36/72/108 arcsec force, streaming, fitted and pressure-corrected full-ring bend with the zero-flow baseline. Record QUMOND-minus-NFW and QUMOND-minus-local-vector differences, the smooth-force apparent bend, and the two opposing major-axis sector estimates. Verify the metadata and noise hash match the development baseline, and do not silently remove failed fits. Report the effect of changing the sign as well as the change from zero flow. One noise draw cannot measure a false-positive rate, coverage, or power. The DDO 52 source velocities are not newly examined in this test.

## Resources and retention

Submit two independent Grammar jobs with four CPUs, 12 GiB and at most one hour each. Each writes four synthetic FITS cubes and small 3DBarolo products, with the analogous prior run occupying 1.12 GB. Reserve 1.6 GiB per job, 3.2 GiB total, and check free space before launch. These are synthetic observational products, not simulation snapshots or backups. Use separate non-overwriting job directories and retain inputs, logs, compact summaries and existing raw data. The later observed-galaxy validation remains masked.
