# Direct early force and shear comparison for Group 480

Grammar 1760668 at 47bc07aa checked the first four force records of the [L11 series](../g480_series_1759522/README.md) and the running L12 series 1759575. The input manifests, common executable, target list, force record hashes and counts were checked. These are interim results pending complete L12 census and solver verification. Grammar 1760669 requests all 13 samples after success.

The [analysis](../../tools/g480_drift.py) retains a pair at equal step index only when |Δa| ≤ 32 ε a11 with ε the double precision machine epsilon. [Both clocks](drift.csv) are recorded. There is no time interpolation. The vector statistic subtracts the regional means on the common L10 mass lattice. The shear uses the [local symmetric trace-free gradient](../g480_octets_1760612/README.md) within L9 octets. All RMS ratios use the current L11 norm for the same statistic. Flagging covers any coarse or fallback visit at either resolution at that epoch.

Fit one scalar growth factor to predict current L11 shear from its initial value. Multiply the initial L12 minus L11 shear difference by this same factor and measure the residual against the current difference. A separate best fit of the initial difference to the current difference gives the minimum residual for any scalar rescaling. Alignment measures the cosine between these two difference tensors.

| Region | Step | Vector RMS | Shear RMS | Alignment with initial difference | Residual after common growth | Minimum residual |
|---|---:|---:|---:|---:|---:|---:|
| Virial intersection | 0 | 0.815% | 11.02% | 1 | 0 | 0 |
| Virial intersection | 1 | 0.815% | 10.89% | 0.536 | 10.52% | 9.19% |
| Virial intersection | 2 | 0.812% | 10.88% | −0.027 | 15.59% | 10.88% |
| Virial intersection | 3 | 0.802% | 10.78% | −0.057 | 15.75% | 10.77% |
| Inner union | 0 | 1.570% | 13.71% | 1 | 0 | 0 |
| Inner union | 1 | 1.542% | 13.12% | 0.551 | 12.66% | 10.95% |
| Inner union | 2 | 1.546% | 13.10% | −0.109 | 19.75% | 13.02% |
| Inner union | 3 | 1.506% | 12.91% | −0.122 | 19.72% | 12.82% |

Maximum absolute clock separation is 2.78 × 10⁻¹⁷. The difference changes spatial pattern by step two despite similar norms. Subtracting the initial pattern scaled by L11 growth increases the residual at steps two and three. At step three the unflagged shear differences remain 11.10% and 12.94%. Only 5 of 384 inner octets were flagged at this step. The paired difference cannot be attributed solely to these current coarse visits. The fields sample undeformed mass labels and do not establish the origin of decorrelation or the uncertainty in an evolved galaxy.

Verify retained outputs with `sha256sum -c artifacts.sha256`. Parent hashes refer to the original run files and staged labels.
