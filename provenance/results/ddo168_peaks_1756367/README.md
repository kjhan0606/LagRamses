# DDO 168 peak selection at fixed spectral support

Grammar 1756367 at d5d3db7 replays all 96 [shared-peak cases](../ddo168_cube_1756349/README.md) for both maps to 1e-12 dex. The shared and separate variants then restrict both fits to the sightlines accepted by both peak selection methods for every window. Separate locates each peak independently in its own smoothed spectrum. At 63 degrees the common selection retains 92.6–93.5% of the original shared moment mask across the three rings combined. Every angular bin is represented.

At 63 degrees the raw log acceleration bends using separate peaks span the following ranges across two ring widths and two angular fits.

| Channels | Natural | Robust | Paired natural minus robust |
| --- | --- | --- | --- |
| 7 | 0.10129 to 0.10619 | 0.09923 to 0.10545 | −0.00216 to +0.00400 |
| 15 | 0.08597 to 0.08957 | 0.07950 to 0.08420 | +0.00373 to +0.00735 |
| 25 | 0.07911 to 0.08370 | 0.08034 to 0.08250 | −0.00123 to +0.00120 |

The close agreement at 25 channels survives separate peaks. Both reductions show a larger bend for a narrow window than a wide one. The window sensitivity exceeds the [fixed-centre QUMOND versus NFW gap](../ddo168_matched_1756313/README.md) at this inclination. The common selection may exclude complex spectra. Neither estimator has been shown to trace circular speed. A pressure correction would need widths and surface densities consistent with the chosen component. Do not combine these raw bends with a correction derived from a different spectral mask.

[Ranges](products/summary.csv) · [Cases](products/cases.csv)
