# A common NFW concentration can reduce the DDO 168 speed separation

Grammar 1755782 at 3903eb0 uses the 512³ [field predictions](../ddo168_refine_1755712/README.md) and [projected error model](../ddo168_projection_1755770/README.md). Each trial holds the halo mass at 3.7506e10 solar masses and varies log10 concentration by up to 0.05 or 0.10 dex around c200 = 9.851. These are chosen search intervals without probability weights. For each inclination and assumed correlation, one concentration minimizes the larger of the two full three-ring distances across the natural and robust maps. We checked zero shift against the prior table and the trial against a 101 point scan including both endpoints. A feasible example suffices to show the degeneracy.

At 46.5 degrees with independent errors a shift of +0.07265 dex gives c200 = 11.644 and reduces the full distances from 3.106 and 3.270 to 0.921 and 0.922. At 63 degrees a shift of -0.01237 dex gives c200 = 9.574 with distances of 0.807 and 0.758. The correlation assumption matters. For adjacent correlation 0.9 the larger residual distances are 2.144 and 1.850 respectively. The optimization targets predicted QUMOND speeds without fitting measured speeds. These results carry no observed preference, significance or halo population probability.

DDO 168 remains a development case. A comparison that uses absolute speed needs independent halo constraints and an observational covariance model. The local bend alone has low forecast separation at the adopted precision.

[Full alternatives](products/alternatives.csv)
