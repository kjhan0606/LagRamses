# Cumulative pressure corrections at matched expansion factors

Grammar 1763767 at 0384cbc6 reads the pressure and thermal records from the [reference](../g480_pfix_run_1763411/README.md) and [half-step](../g480_half_1763541/README.md) runs. It uses the same synchronized states as the [temperature comparison](../g480_temp_1763614/README.md). No evolution was performed here.

The [analysis](../../tools/g480_budget.py) converts each signed pressure increment from erg to code units at its own expansion factor. It sums all leaf visits up to each endpoint and converts the sum to a mass-weighted T/μ equivalent at that endpoint. This accounts for the changing physical energy unit proportional to a⁻². The thermal term uses the committed heating and cooling increments. The remainder includes the initial state, transport, compression, other updates and any numerical error. It is defined by subtraction. It cannot independently test energy conservation.

## Half step minus reference in K

| Epoch | Mean T/μ | Pressure L8 | Pressure finer | Heating and cooling | Remainder | Signed pressure share |
|---|---:|---:|---:|---:|---:|---:|
| 1 | −2.177 | −0.121 | −0.00007 | −1.559 | −0.497 | 5.55% |
| 2 | −4.648 | −1.575 | −0.00259 | −2.110 | −0.960 | 33.93% |
| 3 | −8.370 | −4.932 | −0.00877 | −2.025 | −1.404 | 59.03% |
| 4 | −13.184 | −9.736 | −0.01865 | −1.575 | −1.854 | 73.99% |

At the fourth endpoint the final synchronized visits alone give −6.312 K in pressure differences. The [cumulative differences](offsets.csv) include previous corrections and reach −9.755 K. The signed ratio is an accounting comparison. Earlier corrections can change subsequent transport and thermal rates. The small contribution from refined cells to the whole-box mean does not constrain their temperature per unit mass.

The [regional measurements](../g480_region_1763735/README.md) will address this selection effect. Job 1763768 repeats the budget with a third time step after 1763624. Verify the [per-run values](budget.csv) and other retained files with `sha256sum -c artifacts.sha256`.
