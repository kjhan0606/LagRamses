# Group 480 net thermal source and accepted energy

Grammar 1763143 at 4dd14fcf. The [analysis](../../tools/g480_heat.py) joins the [clock intervals](../g480_clock_1763137/README.md) and [source records](../g480_thermal_1763124/README.md). The control uses the three-step Group 434 LLF calculation as an accounting check. It differs in geometry, depth and numerical method and cannot isolate any one physical effect.

Each [row](ledger.csv) converts energy to erg at each call before summing over a coarse update. Positive and negative effective source increments give heating and cooling magnitudes, with net source equal to their difference. Accepted energy sums the actual changes in total fluid energy across the cooling update before later corrections. The difference column subtracts the net source from the accepted change. It includes internal energy reconstruction effects and is not a direct measure of astrophysical heating. The final column normalizes by the sum of heating and cooling magnitudes. The all and refined rows overlap the per-level rows. Volume times seconds weights the number of leaf updates by cell volume and proper duration.

The separate L8 global inventory checks the accepted change within the archived summation allowance. The source definition follows patch/cuRamses/cooling_fine.kjhan.f90 at 56bc54a3.

The accepted increments across the box were +5.2272 × 10⁵⁶ and +3.5512 × 10⁵⁶ erg. Their differences from the net source divided by the gross source magnitude were 2.88 × 10⁻¹⁰ and 6.73 × 10⁻⁹. For refined sites alone these ratios were 1.64 × 10⁻⁹ and 3.08 × 10⁻⁹. This tests sums over each update. Local discrepancies can cancel and the totals do not establish a temperature distribution.

Verify with `sha256sum -c artifacts.sha256`.
