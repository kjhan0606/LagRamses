# DDO 154 paired bends with disjoint calibration and pressure uncertainty

Grammar 1755797 at e76766d combines [the transfer calculation](../rar_pilot_transfer_1755792/README.md) with the seven-ring [Iorio profile](../ddo154_force_grid_1749741/README.md). Each case uses the 64 kpc, 1024³ fields. We checked the joint and pressure-projected distances against [the earlier fixed halo calculation](../ddo154_pressure_projection_1753425/README.md) at zero concentration offset before using the transferred values.

The two rows of W share five rings. We use the full two-dimensional covariance W C Wᵀ including those common observations. The pressure vector is W applied to twice the log10 ratio of circular to rotation speed. The joint distance uses the same correction in both models. The bounded distance allows each model a different fraction of that template between zero and one. We minimize the whitened distance over their difference in [−1,1]. The free distance removes that direction without any amplitude bound. Both sensitivity cases keep the circular-speed covariance fixed and assume a single template shape. Neither fits a gas equilibrium model.


| Assumed ring errors | Common correction | Bounded difference | Free difference |
|---|---:|---:|---:|
| Diagonal | 0.402–0.608 | 0.372–0.577 | 0.253–0.372 |
| Exponential over 1 kpc | 0.511–0.771 | 0.475–0.734 | 0.383–0.563 |

The ranges cover mass assignments, gas heights and buffer choices on the same galaxy. For the nominal thin layer without a buffer and diagonal errors the fixed and transferred joint distances are 0.585 and 0.597. Allowing different bounded corrections reduces the latter to 0.566. The much smaller unconstrained result of 0.365 requires dropping the amplitude bound. The single-pair CB1989 comparison used different uncertainties and a different statistic. No change between those two datasets can be attributed solely to pressure. Distances compare conditional predictions and give no observed preference for either model.

[All cases](products/pressure.csv) · [Nominal cases](products/nominal.csv) · [Ranges](products/summary.csv)
