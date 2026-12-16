# Spatial distribution of the Group 480 coarse-level discrepancy

Grammar 1763021 at cc46ecbf. The [analysis](../../tools/g480_bandrms.py) inverse transforms the measured displacement divergence and its residual against the [fourth-order prediction](../g480_symbol_1763009/README.md) separately in each of seven Fourier shells. Summing the real-space squared norms recovers each previous global relative error to relative tolerance 10⁻⁸.

The [zones](zones.csv) are defined by periodic chessboard distance to the opposite raw L8 refinement flag. The 25,857 marked sites split at two cells from the nearest unmarked site. The unmarked sites split at two and eight cells from the nearest marked site. Residual fraction is the share of the shell's total squared residual. Local ratio divides RMS error by RMS measured divergence in that zone. A sharp Fourier cut spreads a localized signal into nearby regions. The mask does not specify the full multigrid solve geometry or the evolved AMR hierarchy.

For radii 96 to below 128 the inner region farther than two cells from the flag boundary has local ratio 0.508. The two-cell inner and outer strips give 0.520 and 0.530, and the outer 3–8 cell band gives 0.510. Farther out, 99.29 percent of the volume contributes only 35.79 percent of the residual power, with local ratio 0.0343. Thus the large response extends through the flagged interior. A narrow flag-edge explanation is insufficient. The coarse displacement and density there may represent restricted values. These results give no direct estimate of force error on the finest active leaves.

Verify with `sha256sum -c artifacts.sha256`.
