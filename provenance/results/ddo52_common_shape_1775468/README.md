# DDO 52 | Can the three-ring measurement separate two families of predictions?

Grammar 1775468 used the [compiled gravity calculations](../ddo52_native_gap_1775329/)
and the [previously scored mocks](../ddo52_natural_score_1765015/).
At 72 arcsec we subtract the interpolated log acceleration between
36 and 108 arcsec, with interpolation in log radius. We compare QUMOND
with baryons plus an NFW halo. No observed velocities enter this test.

For each injection we shift each of 36 recovered values by the change
in the predicted contrast. This preserves the original residuals,
including the mean offsets from the pressure correction and recovery
pipeline. The script checks both means and the scatter inferred from
the three-ring covariance. It also reproduces the original counts.
The 90 per cent bands use the original 19 calibration seeds per model.

In the known case we test the exact pair used for the injection.
In the unknown case a model passes if any setting in that family covers
the mock measurement. Different models may use different settings.
A correct identification requires that only the injected family pass.
Both passing and neither passing are separate outcomes in counts.csv.
Ranges across settings reuse the same seeds. They are not confidence
intervals. The unknown case tests sensitivity to the choice of map,
numerical resolution and halo parameters without assigning prior weights.

The natural512 sample holds the H I weighting fixed. The both512 sample
adds the robust map. The fine sample includes equivalent 256 and 512
meshes. The all sample also includes 128. The maps change the predicted
centres only. The experiment does not regenerate the beam, noise or
pressure fits for each map. A fresh mock test would be needed to assign
coverage under these other conditions.

## Unique correct identifications out of 36 per injection

| Allowed settings | Minimum NFW minus QUMOND (dex) | QUMOND | NFW | Width factor at contact |
|---|---:|---:|---:|---:|
| Original single pair | 0.05391 | 19 | 14 | 0.453 |
| Natural map, 512 | 0.04999 | 17 | 14–15 | 0.420 |
| Both maps, 512 | 0.04584 | 12–17 | 10–14 | 0.385 |
| Both maps, 256 and 512 | 0.03994 | 10–17 | 8–10 | 0.336 |
| Both maps, all resolutions | 0.02946 | 6–17 | 4–6 | 0.248 |

The table allows unknown settings. The gap is the lowest NFW prediction
minus the highest QUMOND prediction. Dividing it by the sum of the two
half-widths gives the common factor at which the closest bands touch.
At 512 with both maps the bands would need to shrink to less than
38.5 per cent of their current widths to avoid overlap everywhere.
This geometric criterion gives no exposure time or guarantee of recovery.

At 512 with both maps, 19–24 QUMOND and 20–26 NFW injections passed
both families. No seed selected the wrong family alone. The frequent
ambiguous outcomes limit the value of this statistic as a stand-alone
gravity test. This comparison does not address other halo profiles or
live halo response.
