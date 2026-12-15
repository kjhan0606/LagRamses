# Time interpolation sensitivity of the L11 Group 480 forces

Grammar 1759546 at 90dd2839 used all thirteen [force epochs](../g480_series_1759522/README.md). The [comparison](../../tools/g480_match.py) omits each interior epoch once and evaluates linear interpolation of the block accelerations in expansion factor using the preceding and following observations. The [table](omitted.csv) contains 11 omissions for each of four overlapping regions and three block sizes. Shear and lattice torque always use L10 averages.

| Step omitted | Selection | Relative internal acceleration RMS at L10 | Relative shear norm |
|---|---|---:|---:|
| 1 | Virial intersection | 0.5461% | 2.3843% |
| 1 | Inner union | 0.9716% | 2.7549% |
| 2 | Virial intersection | 0.5438% | 2.2991% |
| 2 | Inner union | 0.9850% | 2.5798% |
| 11 | Virial intersection | 0.5539% | 2.0791% |
| 11 | Inner union | 0.9634% | 2.2694% |

The internal acceleration comparison subtracts one regional mean per field and retains the amplitude change. The omitted-step discrepancy at step two exceeds the [direct threshold difference](../g480_impact_1759796/README.md) in both selections. Those threshold comparisons use equal clocks with no interpolation. The omission uses twice the usual spacing. It supplies neither a bound nor an independent error bar for a shorter interval. In the paired analysis report exact clock matches separately from interpolated rows and retain the actual bracket and weight. This calculation alone cannot isolate time integration error from changes in the mesh and particle sampling.
