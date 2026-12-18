# Opposite gas mass changes inside the initial Group 434 volume

Grammar 1774937 projected four existing snapshots onto the same parent
grid and checked regional masses against independent leaf sums in
1767729 and 1767891. The LCDM endpoints come from separate integrations
from the same initial conditions. The QUMOND endpoints are steps 72
and 195. For this interval, z = 85.87 to 65.58, fractional changes use
the gas mass at the earlier epoch as denominator in each model.

| Model | Fractional change (%) | Parent cells gaining gas out of 15,116 |
|---|---:|---:|
| LCDM | +0.19866 | 7,639 |
| QUMOND | −0.40530 | 0 |

Both global gas masses are constant at the quoted precision. The
QUMOND volume loses gas even though the entire box conserves it.
No other position in the 511 periodic translations has a more negative
QUMOND change. But 124 have a more negative QUMOND minus LCDM change
than the target (−0.60396 percentage points). The two signs differ at
164 translations. The initial QUMOND rate correlates with subsequent
growth at r = 0.9693 across the translations. They share structure and
do not give independent p-values. Coverage and resolution vary.

The fixed region traces neither a bound halo nor the same gas parcels.
A Newtonian baryon-only calculation from identical inputs is needed
to separate gravity from the initial conditions and expansion history.
The [earlier comparison](../g434_growth_pair_1774920/README.md) includes
that control. Its LCDM runs had sinks disabled. Avoid treating the two
intervals as a single LCDM trajectory. Check artifacts.sha256 locally.
