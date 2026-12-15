# DDO 133 radial boundaries with measured gas profiles

Grammar 1754221 (82ea964) repeated the [nine-domain experiment](../ddo133_walls_1754208/README.md) using the [H I profiles](../ddo133_hiwalls_1754218/) at two smoothing widths. Grammar 1754231 produced the [comparison figure](../plot_ddo133_walls_1754231/walls.pdf). The measured input is gas surface density. We did not use observed velocities.

Each entry gives the norm in km/s of the change in the six complex QUMOND minus DC14 third harmonics at 120 Myr. Starting at cell centres of 88 and 186 arcsec, we extended the domain inward or outward by 24 arcsec, or both.

| Gas profile | Inner | Outer | Both | Interaction |
|---|---:|---:|---:|---:|
| Fitted | 0.714 | 0.179 | 0.724 | 0.00079 |
| [11 arcsec](products/11/changes.csv) | 0.835 | 0.187 | 0.845 | 0.00087 |
| [16.5 arcsec](products/16.5/changes.csv) | 0.883 | 0.188 | 0.892 | 0.00091 |

The inner extension still changes the four central rings by 0.421 and 0.450 km/s for the measured profiles. The largest time-step check gave 0.000074 km/s. At 30 Myr the six-ring response to moving the inner edge was about 0.001 km/s for both measured profiles. Its subsequent growth limits interpretation of the late transient. Extending the annulus also changes the amount of gas in the calculation. Test the inner boundary prescription at fixed extent before using these harmonics to discriminate gravity models.
