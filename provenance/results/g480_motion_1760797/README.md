# Group 480 direct velocity comparison

Grammar 1760797 at e22f30f2 verified the inputs and force and kick series from [L11](../g480_sync_1760786/README.md) and [L12](../g480_sync_1760791/README.md). The [analysis](../../tools/g480_motion.py) compares post-kick velocities matched in initial coordinates. The two parent-selected regions overlap. Vector statistics remove the bulk velocity. Shear uses the symmetric trace-free velocity gradient on initial octets.

At step 12 (a = 0.0270483), the [table](motion.csv) gives the following relative L2 discrepancies with L11 in the denominator. Increment compares changes since the initial sample and therefore removes the initial velocity difference. Integral uses the sampled force history to estimate this increment difference.

| Region | Quantity | Final field | Increment | Integral estimate |
|---|---|---:|---:|---:|
| virial_all | vector | 0.146% | 0.487% | 0.483% |
| inner_any | vector | 0.286% | 0.934% | 0.933% |
| virial_all | shear | 1.707% | 6.139% | 6.104% |
| inner_any | shear | 2.167% | 7.358% | 7.347% |

The estimated and measured difference vectors have cosines above 0.992 at step 12. Their residual norms relative to the measured difference still reach 12.30 percent for the virial vector and 10.78 percent for its shear. Agreement in norm alone would miss this. The direct updates confirm a larger resolution dependence in the shear increment. Neither region measures an evolved galaxy or a disc rotation curve.

Verify with `sha256sum -c artifacts.sha256`.
