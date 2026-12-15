# Ideal speed precision in DDO 133

Grammar 1753249 completed on grammar007 in 5 s at
[2c5889f](https://github.com/kjhan0606/LagRamses/tree/2c5889f6335b14d5107bbce6c36e660226956acf).
The job independently reconstructed the model velocities from
the forces. All predicted velocity bends matched half the
[acceleration bends](../ddo133_joint_1753212/README.md).
The [error model](../ddo133_precision_design/README.md) predates
inspection of the force predictions.

## Repeated rings

The [rank check](products/rank.csv) gives eight independent linear
combinations from 20 triplets on ten rings. Four outer triplets on
six rings have rank four. Both operators eliminate exactly two
directions, the additive constant and the slope in log radius.
Whitening the residuals using the nonzero singular values gives
the same projector as ordinary least squares removal of both
directions. The covariance refers to the distinct log speeds.
Overlaps remain relevant even for the four linearly independent
triplets.

## Illustrative sensitivity

Assume independent Gaussian errors with the same standard deviation
s in log10 speed at each radius. For a pair of fixed predictions
with equal prior weights and orthogonal distance d, a correct
assignment probability of 0.9 requires s no larger than d divided
by twice the 0.9 quantile of the standard normal distribution.
The table reports 100 times (10^s − 1) at equality for the closest
pair in each sampled set. The forces use the 62.5 pc grid and
azimuthal means. Both centres are available.

| Set | Halo | Matched sources (%) | Independent alternatives (%) |
| --- | --- | --- | --- |
| Broad | NFW | 0.4780 | 0.2712 |
| Broad | DC14 | 0.2568 | 0.2299 |
| Outer | NFW | 0.3485 | 0.1300 |
| Outer | DC14 | 0.1763 | 0.0600 |

For independent outer alternatives at the published centre alone,
the corresponding thresholds are 0.228 and 0.060 per cent.
The pair minimizing d may differ from the pair minimizing the
largest bend difference. The [full table](products/precision.csv)
also gives raw speed differences at the pair minimizing d. Raw
differences need a separate optimization for comparisons with
the absolute speed scale retained.

The thresholds concern a finite set of model predictions, without
any measured velocity errors or covariances. No beam correction or
pressure and streaming model enters the calculation. The results
cannot establish detection or rejection of a gravity model.
