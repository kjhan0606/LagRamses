# G451 QUMOND fields from redshift 39 to 29

Grammar job 1913546 restored the field on 48,640,530 leaf cells.
The gradient norm agreed with the [preceding output](../g451_z29_q_1913546/overlap.json)
to the precision of the log. The [record](records.txt.gz) covers that
initial solution and three field reports for each of 180 intervals.
Each interval ends at the time at which the next one starts. After
the code wrote output 6, it logged a proposed step at index 959 and
exited. The [end of the log](finish.txt.gz) and the
[output header](info_00006.txt.gz) place the saved state at that
index with 49,116,852 leaf cells. There is no completed interval
from 959 to 960.

Across all 541 reports, the maximum relative residual was 8.31 × 10⁻¹⁰
for the Newtonian potential and 9.93 × 10⁻¹⁰ for the QUMOND potential.
Both fell below the solver tolerance of 10⁻⁹. The largest absolute
net phantom source divided by the integral of its absolute value
was 5.91 × 10⁻¹⁵. The norm of the potential gradient stayed positive.
These checks cover the discrete equations. They cannot establish
local force accuracy near refinement boundaries, energy conservation
or rotational support. The [energy diagnostic](../g451_qumond_energy_1913546/)
explains why the code reports zero potential energy here.

The writer expects the predictor to construct the field on restart.
A new run must compare its initial field with the last report here.
The log alone cannot verify a future restart.

## Reproduction

Run the commands here with the [writer records](../g451_z29_q_1913546/)
and [binary digest](../g451_qumond_energy_1913546/binary.sha256)
in their sibling directories.

```sh
sha256sum --strict --quiet -c bundle.sha256
python3 -IsB verify.py | cmp - verified.txt
```

Pass the original rank_0.log as an argument to verify.py to check
its digest against the writer manifest and reproduce the excerpts
byte for byte. The compressed files contain the original line breaks.
The verifier checks the order and times of the field reports, the
leaf counts before and after each update, and the end state against
the snapshot metadata. It does not require a copy of the hydro arrays.
