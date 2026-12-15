# DDO 52 — does mesh coverage change the sign of the predicted bend difference?

[Figure](../plot_ddo52_amr_gap_1753742/ddo52.pdf) · [Paired values](gaps.csv) · [Summary](analysis.log) · [0.50 kpc fields and bend definition](../ddo52_amr_extent_1753690/README.md) · [0.25 kpc fields](../ddo52_amr_extent_1753712/extent.json)

For the same H I reduction, subtract the bend of the Newtonian baryons plus halo from the QUMOND bend. A negative difference means a deeper dip in log acceleration at 72 arcsec relative to the line through 36 and 108 arcsec in log radius. Both resolutions give a negative difference for all 144 combinations of two reductions, two halo families, nine halo assignments and four refinement regions. These are sensitivity checks on one galaxy. The upper panels show the nominal assignment and the span across nine assignments at 0.25 kpc. The lower panels show the QUMOND bend alone on the adaptive mesh minus its matched FFT value in thousandths of a dex.

At in-plane half-width 8 kpc, the following values combine both reductions. Mesh is the maximum absolute difference between adaptive and matched uniform predictions of the model gap. Source compares the matched and original uniform density representations. Shift compares adaptive predictions at 0.25 and 0.50 kpc. All values are in dex.

| Halo | Vertical half-width (kpc) | Adaptive gap range at 0.25 kpc | Max mesh | Max source | Max shift |
|---|---:|---:|---:|---:|---:|
| NFW | 1 | −0.05356 to −0.04219 | 0.000617 | 0.000025 | 0.00929 |
| NFW | 2 | −0.05321 to −0.04204 | 0.000966 | 0.000020 | 0.00774 |
| DC14 | 1 | −0.08397 to −0.04354 | 0.000680 | 0.000021 | 0.00847 |
| DC14 | 2 | −0.08366 to −0.04347 | 0.000975 | 0.000019 | 0.00687 |

Increasing the vertical extent reduced the QUMOND mesh difference at 0.50 kpc but increased it at 0.25 kpc at fixed in-plane half-width. The sign is stable across these tests. The amplitude still depends on cell size, and the 0.2 kpc gas scale height remains below one fine cell. Test finer spacing before choosing a fixed refinement region.

Grammar 1753712 repeated the sparse static calculation after 1753704 reached the former mesh balancing iteration limit. Grammar 1753713 reproduced the archived uniform-grid gaps for 36 cases at three resolutions to 1e-12 dex using their original ring samples before computing the paired table. Grammar 1753742 produced the figure. The new fields use second-order forces and 128 azimuths. This test does not validate the compiled lagRamses AMR boundaries or model galaxy formation.

The [previous observed bend](../ddo52_score_1662465/README.md) is −0.03260 dex with a first-order uncertainty of 0.10105 dex if speed errors are independent. Ring covariance is unavailable. The numerical separation alone cannot establish an observational preference. The original predictions and scoring remain unchanged.
