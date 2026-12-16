# Nested averages and the Group 480 trace

Grammar 1763044 at 5ef5b185. The [comparison](../../tools/g480_traceband.py) reads the same total-matter realization as the [operator test](../g480_symbol_1763009/README.md). It checks the density contrast, three displacement components and three velocity components on each overlap from L8 through L11. For each parent, average its eight children in double precision using the header origins. Compare those averages with the stored parent field. The [octet table](octets.csv) uses the parent field as the relative RMS denominator.

The [shell table](zones.csv) repeats the inverse transform with three disjoint regions on L8. They are the 2,930 traced sites, the other sites covered by the L9 rectangle and the remainder of the periodic box. The [raw flag](../g480_bandrms_1763021/README.md) is smaller than this rectangle. A Fourier shell filter is nonlocal and spatial fractions describe the filtered field. These measurements do not give the fine-level particle force error.

At all three level transitions the relative RMS discrepancies in both samples stay below 3 × 10⁻⁸ for every field. This supports arithmetic restriction at float32 precision. The coarse field in the overlap cannot be treated as an independent single-resolution solution.

In the 96 to below 128 shell, the measured relative residual is 0.514 on the trace, 0.507 elsewhere in the rectangle and 0.0225 outside. The rectangle occupies about 0.95 percent of the box and contains 84.6 percent of the filtered residual power. The trace ratios in the preceding three shells are 0.00737, 0.0476 and 0.198. These are consistent with a breakdown of the uniform-grid approximation in the covered region. Restriction agreement alone does not identify every source of residual.

Verify with `sha256sum -c artifacts.sha256`.
