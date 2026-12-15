# L8 half-step mass and acceleration checks

Grammar 1756328 used f6cdbd9 on [the completed replay](../qumond_eightroom_1756322/README.md).
The inventory includes gas, surviving stellar mass, sink mass and
the cumulative 10% radiated share of accreted gas. The two sink
representations must agree in mass. The analysis checks all 16
gas updates and inventories and aligns every second endpoint with
the L7 times and scale factors. The time columns in the CSV use
the earlier L7 export labels 0, 6 and 16, corresponding to L8
steps 0, 6 and 16 and L7 steps 0, 3 and 8.

The frozen 256³ and 512³ references copy each native leaf's
total density, including the original broad particle deposition.
The eight mean force vectors are normalized by the time-matched
original L5 256³ acceleration norm. Source change compares the
L8 and L7 512³ fields at matched time and includes changes in
both the mesh and integration step. The largest individual error
uses that subcube's own reference norm.

| L8 step | Compiled vs 512³ | 256³ to 512³ | Source change | Largest individual error |
|---|---:|---:|---:|---:|
| 0 | 0.3190% | 0.2302% | 0 | 0.3445% |
| 6 | 0.3188% | 0.2291% | 0.1821% | 0.3464% |
| 16 | 0.3244% | 0.2307% | 0.8145% | 0.3458% |

The maximum absolute mass drift was 2.1761e-14 or less in code
units. A physical sink first appeared after update 8. Update 16
ended with 123423 stars and one physical sink.

The final change between references based on different evolved
sources exceeds the difference between the compiled and reference
fields at fixed L8 density. These are distinct sensitivities and
must not be added as independent error bars. The [temporal comparison](../qumond_timefields_1756436/README.md)
also found substantial seed displacement. The [deposition test](../qumond_widthratio_1756489/README.md)
held the source history fixed. Neither this synthetic experiment nor
its eight correlated subvolumes establish a converged galaxy RAR.

[Checks](summary.txt) · [Residuals](rms.csv) · [Forces](vectors.csv)
