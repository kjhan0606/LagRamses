# Continuous Circinus M/L and frame feasibility

Grammar 1761692 at 56ece0b2 extends the [two endpoint calculations](../circ_frame_1761670/README.md). Each triple has its own freely chosen planar frame offset and a shared mass-to-light ratio in [0.5,0.7] across all 33 opposing pairs. The [input fields](../circ_odd_1761639/README.md) remain fixed and measured velocities remain sealed.

Minimize the maximum of |d + u·n| − η m over the pairs. Here d and m are the half difference and mean of opposing accelerations, each affine in the global stellar mass-to-light ratio. The parameter η equals tanh(0.05 ln(10)/2). The [solver](../../tools/circ_ml.py) checks the optimum against a bound from the dual multipliers, including the finite interval of stellar mass-to-light ratios. For a strictly negative optimum the corrected projections must be positive and satisfy the dex condition. A strictly positive optimum excludes the entire interval. A near-zero result would stop the calculation for review. Synthetic tests include a case with only interior solutions.

The loss, ax and ay columns use 10⁻¹¹ m/s². Loss is an absolute acceleration margin at a fixed ratio tolerance. [Each summary row](summary.csv) retains the smallest margin and number passing among 2176 [trial triples](trials.csv).

## Results

No feasible triple among 8704 overlapping trials. All four minima occur at middle radius 568 arcsec, M/L = 0.5, 32 arcsec softening and the clipped radial profile with sector pair 4 omitted. The smallest margin is 3.353 × 10⁻¹⁴ m/s² for the full 32-sector reconstruction. The margin only certifies infeasibility for the supplied fields. The foreground, deprojection and numerical field uncertainties have no demonstrated bound below this margin. Retain Circinus as an exploratory sensitivity case.

Verify with `sha256sum -c artifacts.sha256`.
