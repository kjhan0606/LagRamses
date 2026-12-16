# Sensitivity to a single halo shared by three radii

Grammar 1763999 at a64e4b4a applies the [DDO 52 grid](../../tools/ddo52_fixed_field.py) to the [fine fields](../angst_field_1763987/fields.csv) after inspecting the nominal model differences. This exploratory test keeps the observed velocities sealed. Offsets are −0.15, 0 and +0.15 dex in stellar mass at fixed halo mass and −0.11, 0 and +0.11 dex in concentration. The nominal case must reproduce all three stored speed differences.

The [summary](summary.csv) counts uniformly negative and uniformly positive QUMOND minus NFW-total speed differences among the [nine cases](halos.csv). Each case uses one halo across the three radii. The minimum of the largest absolute difference across radii in km/s is:

| Galaxy | M/L 0.5 | M/L 0.7 |
|---|---:|---:|
| DDO 99 | 1.138 | 1.348 |
| DDO 190 | 0.712 | 0.938 |

For DDO 99 six cases keep QUMOND below the NFW prediction at every radius for either normalization. The sign can reverse at 72 and 104 arcsec. The closest approach at 40 arcsec for M/L = 0.7 is 0.109 km/s, smaller than the nominal mesh shift there. For DDO 190 six cases keep QUMOND above NFW at all radii, while two cases at M/L = 0.5 and one at 0.7 reverse the entire ordering.

The sign stability seen under [mesh changes](../angst_grid_1763993/README.md) does not carry over to halo uncertainty. The grid has no probability weights. The minima are examples of overlap selected using model predictions and do not constitute independent halo constraints. Keep the angular signal separate and test geometry, beam and pressure effects before assessing discrimination.

Verify with `sha256sum -c artifacts.sha256`.
