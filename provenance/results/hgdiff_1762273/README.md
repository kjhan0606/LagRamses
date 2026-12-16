# Common frame and differential constraints

Grammar 1762273 at 67e0aa0f reuses the [frame analysis](../hgframe_1762258/README.md) and [map assumptions](../hgmatch_1762246/README.md). This research made use of data from WSRT HALOGAS-DR1. No kinematic data enter.

The [joint calculation](joint.csv) fits one M/L in [0.5,0.7] and one constant vector per geometry, projection, softening and stellar treatment across the union of all selected rings. NGC 2541 has 66 pairs from 40 to 120 arcsec and NGC 4414 has 77 from 40 to 136 arcsec. The spacing of the union is 16 arcsec. The original triples are spaced by 32 arcsec. These correlated constraints test simultaneous feasibility. The vector and loss have units of 10⁻¹⁰ m/s².

The separate [differential test](cases.csv) gives each of 11 opposing directions its own additive shift within one triple. For a fixed M/L, positive means m and opposing half differences d, allowed shifts at radius i form intervals centred at −dᵢ with half-width η mᵢ. A common shift exists at that angle exactly when |dᵢ − dⱼ| ≤ η(mᵢ + mⱼ) for every pair of radii. Intersect these affine constraints over M/L for all angles. This relaxation is a diagnostic and does not represent a physical frame. Each [summary](summary.csv) row reports the joint count out of 16 and per-triple planar and relaxed counts out of total.

With measured light asymmetry retained, every NGC 4414 joint case passes (32/32), while NGC 2541 fails even the per-angle relaxation (0/64 triples). Symmetrizing the light makes all cases pass in both tests. The radial mismatch in NGC 2541 survives the relaxation under the supplied map choices. For NGC 4414 the freely chosen vector still needs a physical origin. Determine the frame independently from the mass distribution before considering any velocity test. No gravity model is selected.

Verify with `sha256sum -c artifacts.sha256`.
