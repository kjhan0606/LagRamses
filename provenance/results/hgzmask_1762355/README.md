# Target coverage and the isolated finite-layer mismatch

Grammar 1762355 at 46faf9f5 joins [isolated accelerations](../hgz_1762299/README.md) to the [SIP](../hgmask_1762207/README.md) and [TAN](../hgtan_1762213/README.md) S4G sectors. This research made use of data from WSRT HALOGAS-DR1. No observed velocities enter.

The [diagnostic](../../tools/hgzmask.py) checks the fixed seven-ring test with all 77 pairs, then drops pairs with under half of the pixels usable on either side. The strictest sensitivity rule removes an entire direction at every radius if any of its seven pairs fails that coverage check. These post hoc deletions probe the source of a failure. They do not change the selection rule. In [cases](cases.csv), rmax and kmax identify the original peak mismatch at stellar M/L 0.6, with k in units of π/32. Covered tests the original peak pair and worst uses only retained pairs.

In the [summary](summary.csv) each height has 32 correlated settings. The original peak pair clears the coverage check in every setting. The retained counts are 73–76 pairs or 56–70 after excluding whole directions. No setting admits a common M/L in [0.5,0.7] within 0.05 dex under any rule. The extremes of the maximum mismatch at M/L 0.6 are unchanged. This targets missing photometry at the force evaluation sites. The gravitational influence of interpolated source pixels elsewhere remains untested.

Verify with `sha256sum -c artifacts.sha256`.
