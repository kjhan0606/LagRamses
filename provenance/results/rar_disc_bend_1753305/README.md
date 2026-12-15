# Resolution dependence of local rotation-curve shape

Grammar 1753293 and 1753305 reanalyse the checksum-pinned smooth prescribed disc table from 1275827. The second job holds the 16 common centres at 1.109–2.016 kpc fixed. Both jobs produced identical individual contrasts. The input compares a prescribed truncated NFW halo plus baryons with a solved QUMOND field from the same baryons. Finest cell widths were 156.25 and 78.125 pc. The original sampling uses 128 azimuths per ring, symmetric midplane interpolation and 32 radii over 0.625–2.5 kpc. Reconstruct each coarse value as fine divided by one plus the stored fractional shift.

For each model the bend is log10 inward acceleration at a centre minus linear interpolation in log radius between its flanking radii. This removes a local power law. Subtract the QUMOND bend from the halo bend to obtain D. The percentages give RMS(D_fine − D_coarse) divided by RMS(D_fine) over the indicated centres. Sign reversals refer to D, not to the direction of gravity.

| Centre to flank (pc) | Available centres | Shift ratio, available | Shift ratio, common | Sign flips, common |
| --- | --- | --- | --- | --- |
| 60.5 | 30 | 130.7% | 136.7% | 5/16 |
| 121.0 | 28 | 24.1% | 18.4% | 0/16 |
| 181.5 | 26 | 10.8% | 6.6% | 0/16 |
| 241.9 | 24 | 10.1% | 11.2% | 0/16 |
| 362.9 | 20 | 6.4% | 5.3% | 0/16 |
| 483.9 | 16 | 4.2% | 4.2% | 0/16 |

The shortest spacing is below both cell widths. Its fine contrast RMS is only 0.000162 dex over 30 centres, smaller than the 0.000211 dex resolution shift. The smooth full log acceleration ratio shifts by 0.00208 dex RMS. Thus relative stability of the full curve cannot certify a local discriminator. The common-centre result is nonmonotonic at 181–242 pc. Wider contrasts include more of the global profile. These overlapping triplets are correlated. Two resolutions of one synthetic source provide no universal physical cutoff or observational significance. Require target-specific convergence of the signed contrast and beam-matched sampling before using a feature in a held-out test.
