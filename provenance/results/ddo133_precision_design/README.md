# DDO 133 velocity precision from overlapping triplets

## Follow up to the joint comparison

Before reading any gravity predictions, quantify the information
content of [both sets of triplets](../ddo133_maps_1753106/README.md).
Let A be the matrix of linear interpolation residuals in log radius
on the distinct rings of a set. Each row has weights (f−1,1,−f).
Check the two null directions of constant and log radius. Compute
the actual rank with a singular value decomposition. Compare with
a direct least squares removal of the constant and slope whenever
the rank equals the number of radii minus two.

Use the same finite set of QUMOND and halo predictions as the joint
comparison. A bend of log acceleration is twice the bend of log
circular speed. The benchmark assumes equal independent errors
of dispersion s in log10 speed at distinct radii. In bend space
the covariance is s² A Aᵀ for log10 speed. Do not count reused
radii as independent. Use the pseudoinverse on the nonzero singular
directions. Determine the minimum Euclidean separation d in the
resulting orthogonal ring coordinates over matched sources and
over sources varied independently. Report the envelope across the
two centres and the subset at the centre used for the published rings.
No adjustment of the allowed sources is permitted after inspecting
the outcome.

For a fixed pair with equal prior weights and common Gaussian
covariance, the optimal probability of a correct assignment is
Φ(d/(2s)). Report the largest s permitting 90 per cent recovery
for the closest sampled pair. Also report the corresponding positive
fractional speed perturbation 10^s−1. The result is an illustrative
necessary precision for separating every sampled pair under the
assumed error law. Composite classification can be harder. No
measured velocity errors, model probabilities, beam covariance,
pressure corrections, or streaming estimates enter the benchmark.
Compare changes in the same orthogonal coordinates under refinement
and box enlargement at the selected pair.
