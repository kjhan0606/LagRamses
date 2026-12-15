# IC 5152 wide apertures and the NGC 1313 comparison

The [map screen](../lvhis_na_1759984/README.md) excluded both galaxies from the original 32 arcsec test. The [exploratory design](../ic5152_inputs/README.md) uses wider apertures. No velocity maps or spectral data enter.

## Radio footprint

Grammar 1760045 stopped before solving the field because distant islands exceeded the box. [Grammar 1760060](icfoot_1760060/components.csv) found 143 disjoint positive regions with either four or eight neighbours. The central 11,276 pixels contain 99.7664 per cent of the positive integrated flux. Both origins and all 132 samples per origin fall on that component. The calculation uses this component without rescaling its flux. The status of the other islands is unknown. The estimate from scaling the component to 98.4 Jy km/s assumes any missing flux follows the same spatial pattern.

## Tests

The [field calculation](../../tools/ic5152.py) uses the same resolved stars and H I with helium for Newtonian baryons, a spherical NFW control assigned from stellar mass, and a periodic QUMOND field solved in three dimensions. For a halo centred on the sampling rings the NFW term cancels from the difference between opposing rays. Stellar and gas scale heights, a flat geometry, and omission of molecular gas limit interpretation. The force calculation tests neither hydrodynamic equilibrium nor the full population of cosmological haloes.

For each triple and each geometry require the largest absolute log10 ratio of opposing inward baryonic accelerations to be at most 0.05 dex. Check the raw field and the field relative to the chosen centre. The relaxed bound allows an arbitrary uniform frame acceleration separately for each triple and a continuum of stellar and gas normalizations, following [NGC 1313](../ngc1313_wide_1760010/README.md). This optimization uses the linearity of Newtonian forces alone.

## Sensitivity to the origin

The [joint calculation](icjoint_1760085/joint.csv) requires one frame vector for both triples in each configuration. Each row pools all 66 pairs. The four numerical settings, two origins and two stellar mass-to-light ratios describe the same galaxy. The 16 rows share data.

| Frame prescription | Cases passing both | Interpretation |
|---|---:|---|
| Raw field | 8/16 | Every LVHIS case passes, every S4G case fails |
| Subtract the field at the selected centre | 0/16 | Some accelerations cease to point inward |
| Free planar acceleration shared by both triples | 16/16 | Best possible discrepancies span 0.02644 to 0.04606 dex |

The optimized vector is a sensitivity diagnostic. It has no observational calibration. The [opposite-side contrast](icjoint_1760085/features.csv) takes the difference of opposing radial accelerations, averages over the eleven angles, then subtracts interpolation in log radius from the middle value. A spatially constant vector cancels exactly in this statistic. The calculation verifies this cancellation for the QUMOND minus halo contrast. The selection on the maximum pointwise discrepancy retains frame dependence.

## Numerical comparisons

[1760074](ic5152_1760074/screen.csv) uses 125 pc cells in a 16 kpc box. [1760075](ic5152_1760075/screen.csv) halves the spacing. [1760076](ic5152_1760076/screen.csv) doubles the box at 125 pc spacing. [1760077](ic5152_1760077/screen.csv) assigns gas pixels at their centres instead of 4 × 4 subpixels on the 62.5 pc mesh. Both stellar and radio samples first enter the same 31.25 pc deposition grid.

The [relative force norms](lvhis_even_1760078/sensitivity.csv) compare 66 inward acceleration samples per triple. Refining the mesh changes the raw QUMOND field by 0.89–1.18 per cent and the centre-subtracted field by 7.46–13.92 per cent. Doubling the box changes the raw field by 0.42–0.55 per cent. The pixel sampling change gives 0.37–0.51 per cent. Centre-subtracted predictions require further resolution checks.

## Between galaxies

[1760078](lvhis_even_1760078/pairs.csv) compares the mean of both sides in each of the two IC 5152 triples against the thirteen [NGC 1313 triples](../ngc1313_wide_1760010/README.md). The nominal comparison uses the infrared centre, M/L 0.5, the fine IC 5152 calculation and the 421.3 arcsec NGC 1313 aperture. Eleven of 26 pairs match at the middle radius alone. None matches at all three radii. The minimum maximum discrepancy is 0.10391 dex at middle radii 168 and 360 arcsec. Allowing both origins raises this minimum to 0.10495 dex. The worst case across all independent combinations of the available configurations has a minimum of 0.22480 dex. The two galaxies sample different physical scales and beam widths.

## Separating the three centres

[Grammar 1760093](iccross_1760093/crossed.csv) repeated the fine calculation. On each fixed field, vary the position of the rings independently of the mesh origin and spherical halo centre. Positions differ by 6.751 arcsec on the sky. Native samples reproduce the saved acceleration vectors. The halo is projected about its own centre, so its contribution need not cancel if that centre differs from the ring origin. The table gives the full range over both mesh origins, both halo centres and both mass-to-light ratios. Gap is the signed opposing contrast of QUMOND minus the sum of Newtonian baryons and the halo, in units of 10⁻¹³ m s⁻².

| Middle radius | Ring origin | Raw mismatch (dex) | Gap |
|---|---|---:|---:|
| 168 arcsec | LVHIS | 0.03490–0.03864 | +3.84 to +5.81 |
| 168 arcsec | S4G | 0.07778–0.07809 | +10.69 to +14.28 |
| 184 arcsec | LVHIS | 0.02406–0.03109 | −5.64 to −4.88 |
| 184 arcsec | S4G | 0.06677–0.06684 | +3.84 to +5.84 |

The 184 arcsec contrast reverses sign even with mesh and halo fixed. At 168 arcsec the sign persists but the amplitude depends on the ring origin. The QUMOND contrast relative to the empirical RAR has the same sign pattern. Neither aperture passes the original acceleration requirement at both centres. Keep velocities sealed. The two catalogue positions give no estimate of the probability of miscentring. A test on the sky requires independent centring and forward modelling of beam mixing and noncircular motions.

Each archived directory contains a job script, revision and local hashes. Verify with sha256sum -c artifacts.sha256. Parent manifests refer to original cluster paths.
