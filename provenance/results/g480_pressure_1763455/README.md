# Group 480 pressure correction regression

Grammar 1763455 used the [12-step reference](../g480_twelve_1763185/zoom/ledger.csv) at 87fcb4fe. The [analysis](../../tools/g480_pressure_by_step.py) reconstructed 75 step and level combinations using synthetic corrections with equal additions and removals. The recovered net fraction is zero and the gross fraction is two relative to the summed heating and cooling magnitudes. The test rejected missing and repeated records and an altered thermal normalization. These are software checks only.

Grammar 1763460 depends on both this test and the 1763411 instrumented replay. It will compare aggregate leaf counts, call counts and gross thermal energies against the uninstrumented ledger. Gross pressure changes compare the sum of absolute energy changes with the gross thermal source work in each interval. A large ratio can arise from weak thermal sources, so also inspect the ratio to summed absolute internal energies immediately before correction. The latter counts repeated leaf updates. Neither quantity measures the fraction of supernova energy delivered to dark matter.

Verify the archived regression with `sha256sum -c artifacts.sha256`.
