# Cumulative source differences between the two shorter intervals

Grammar 1763768 at 0384cbc6 extends the [two-step-size budget](../g480_budget_1763767/README.md) to the [quarter interval](../g480_quarter_1763624/README.md). The [offsets](offsets.csv) use signed increments converted separately at each update. The table shows the quarter minus half interval, expressed in equivalent K of T/μ.

| Epoch | Total | L8 pressure | Refined pressure | Heating and cooling | Remainder |
|---|---:|---:|---:|---:|---:|
| 1 | −0.9821 | −0.0002 | 0 | −0.6745 | −0.3074 |
| 2 | −1.6294 | −0.0576 | −0.00002 | −0.9680 | −0.6037 |
| 3 | −2.4324 | −0.5326 | −0.00072 | −0.9932 | −0.9058 |
| 4 | −3.9827 | −1.9158 | −0.00326 | −0.8301 | −1.2336 |

At epoch four the signed pressure share drops from 73.99 percent for the first subdivision to 48.18 percent for the second. The last synchronized pressure change alone contributes −0.9664 K. Pressure correction and thermal source changes can affect subsequent transport. The residual is a difference by construction and includes all other terms. Neither this budget nor a small final correction measures the physical error of the zoom gas.

Verify with `sha256sum -c artifacts.sha256`.
