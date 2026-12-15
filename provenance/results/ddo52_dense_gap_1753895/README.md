# DDO 52 adaptive grid comparison at common azimuths

Grammar 1753877 recovered the three archived sets of 128-angle ring medians and bends within 1e-12. Grammar 1753895 checked all original [halo comparisons](../ddo52_amr_gap_1753760/README.md) before comparing 128, 2048 and 4096 angular samples. Both sets of input and product hashes passed. [Paired table](paired.csv) · [Summary](analysis.log) · [Adaptive fields](../ddo52_amr_dense_1753877/analysis.log)

The signed quantity is the QUMOND bend minus each reference bend. All values below use thousandths of a dex. The range and maximum adaptive versus density-matched uniform difference use 0.125 kpc cells. The last spatial step halves 0.250 kpc. The angular column gives the maximum absolute difference from 2048 to 4096 azimuths over all three spatial resolutions. The other columns use 4096 azimuths.

| Reference | Finest range | Max mesh | Max last spatial change | Max angular change |
|---|---:|---:|---:|---:|
| Empirical RAR | −19.71 to −18.33 | 0.709 | 2.360 | 0.128 |
| NFW | −56.77 to −46.33 | 1.165 | 5.276 | 0.100 |
| DC14 | −86.93 to −46.97 | 1.164 | 4.951 | 0.108 |

All 144 halo and eight empirical comparisons gave negative differences at all three spacings. Only 54 of 72 pairs per halo family and six of eight empirical pairs showed a smaller change on the final halving of the cell width. The unchanged sign and improved angular sampling do not imply a spatial convergence order. These are sensitivity settings for one galaxy using a static Python reconstruction. They do not validate compiled AMR evolution, replace a live halo, or establish a preference from observed speeds.
