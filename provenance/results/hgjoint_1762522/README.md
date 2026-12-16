# Mean acceleration and odd bends with continuously varying halo scales

Grammar 1762522 at cb18762c. This research made use of data from WSRT HALOGAS-DR1. The [pixel forces](../hgleak_1762479/README.md) are synthetic. The [four-scale test](../hgmean_1762507/README.md) is replayed for both families on all three meshes and at both matched heights. No observed kinematics enter. This candidate failed the joint baryonic matching rule.

The [fit](../../tools/hgjoint.py) minimizes the sum of training mean squared errors on the four mean accelerations and w times the mean squared residual on 22 signed opposing bends at 72 and 104 arcsec. The training radii are 40, 72, 104 and 136 arcsec. The 56, 88 and 120 arcsec rings are excluded from the loss. The mean is over 22 sampled positions on each ring. All quantities refer to the full beam-weighted radial force. Equal weight w=1 assigns equal importance to the two groups in acceleration units. The other weights are sensitivity choices, without a data covariance or physical prior.

For each log scale, solve the bounded linear problem for M/L in [0.5,0.7] and nonnegative amplitude at 88 arcsec. Search from 5.5 through 1408 arcsec, refining all detected local minima and comparing endpoints. Compare 129 and 257 initial log-scale samples and cross-check the selected coefficients against bounded least squares. These checks establish numerical agreement on the sampled searches without proving a global bound on arbitrary profiles.

The [cases](cases.csv) include 84 fits. The [summary](summary.csv) gives the fine mesh training and held RMS values for both groups, plus changes in the held signed bend vector on changing spacing and box size, with parameters refitted. Errors use 10⁻¹⁰ m/s². The errors archive concatenates the four training means, 22 training bends, three held means and 11 held bend values. Held errors measure consistency on different rings of the same galaxy. They have no interpretation as significance.

## Findings

At w=1 the core has lower held mean and held bend errors than NFW for both heights and all three meshes. Fine-grid values are as follows.

| Height | Model | Scale (arcsec) | M/L | Held mean | Held bend |
| --- | --- | ---: | ---: | ---: | ---: |
| 4 | NFW | 153.39 | 0.5701 | 0.01249 | 0.00879 |
| 4 | Core | 40.87 | 0.6089 | 0.00827 | 0.00552 |
| 8 | NFW | 158.46 | 0.5692 | 0.01032 | 0.00691 |
| 8 | Core | 44.76 | 0.6175 | 0.00685 | 0.00377 |

The fine-grid core fit to training means alone selects scales near 14 arcsec and has larger held mean and bend errors than NFW at both heights. Giving bends even weight 0.01 moves its optimum above 36 arcsec. At w=0.1 core improves held bends but NFW still has smaller held mean errors. For w=100 and 1000 the NFW scale hits the upper search boundary. No family ranking survives all choices of objective. In particular the earlier conclusion about the core advantage in predicting bends after fitting means alone depended on the sparse scale grid.

The results compare how well analytic halo families mimic QUMOND. They cannot prefer a law of gravity or establish a halo population. Both fitted scale and M/L need independent constraints. Test whether two distinct core solutions coexist near the sharp transition in weight.

Verify with `sha256sum -c artifacts.sha256`.
