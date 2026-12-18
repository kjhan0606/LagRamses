# Sensitivity to the location of the Group 434 mask

Grammar 1774317 translated the original 15,116-cell mask by multiples
of 32 cells along each periodic axis of the 256³ GRAFIC parent at z=99.
The zero offset reproduces [the original measurement](../g434_path_compare_1774308/README.md).
The remaining 511 offsets sample the same volume with the same shape.
We subtracted the local mean separately for every field and offset.

| Correlation | Whole box | Group 434 | Median shift | Negative shifts | Shifts below Group 434 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Density contrast | 0.1275 | −0.2280 | 0.0195 | 237 | 35 |
| Gas velocity | 0.6858 | −0.4197 | 0.3556 | 97 | 15 |

The selected region starts with unusually weak alignment of gas velocity
fluctuations. Overlapping regions, shared long modes and selection in
LCDM preclude a p-value or a population inference from these counts.
Use Group 434 as a numerical control. For any target sample, report
initial spatial alignment alongside the selection rule before examining
the evolved fields. Do not select only highly correlated regions.
