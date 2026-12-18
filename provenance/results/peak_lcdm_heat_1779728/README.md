# Where the LCDM thermal difference enters the energy budget

Grammar 1779728 compared the [same parent](../peak_parent_lepoch_1775998/)
at a = 0.020007157295234. The only namelist change was the expansion
step cap. Each row uses specific code energies converted at the final
epoch to (km/s)². These sums do not integrate physical luminosity.

| Quantity | 7 steps | 28 steps | Change |
|---|---:|---:|---:|
| Final internal energy | 2.983692 | 2.551957 | −0.431735 |
| Signed heating minus cooling | −0.114375 | −0.008965 | +0.105410 |
| Applied minus signed change | +0.513080 | +0.009092 | −0.503988 |
| Applied change | +0.398704 | +0.000127 | −0.398578 |
| Final internal energy less applied change | 2.584988 | 2.551831 | −0.033157 |

The change in the applied term accounts for about 92% of the final
difference in this additive budget. Five of seven coarse updates have
opposite signs for the signed and applied increments. None of the 28
finer updates does. Across all calls, the largest absolute difference
between the applied increment and the gas inventory change is below
5e−11 in these units.

The cooling kernel reports the effective temperature increment and
the change in total gas energy after reconstructing the state. These
can differ when the initial thermal state is limited. Separate cell
histories would be needed to attribute the excess to a particular
operation. Subsequent dynamics can respond to earlier thermal updates.
The budget cannot isolate the causal effect of switching off cooling.

Run 1779724 reduces the cap from 0.025 to 0.00625 and increases the
step ceiling to 128. Job 1779729 repeats this accounting after success.
Neither convergence nor a correction to the gas solver is inferred here.
