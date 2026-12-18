# Negative gas energy before the old gravity kick

The uniform 256³ QUMOND replay 1773663 failed at the original step 311.
Grammar 1773676 parsed all 9952 rank and stage records. Rank 13 in the
one-based solver log recorded one nonpositive cell, local index 397413,
at both stages. Its density and post-kick energy agree with the printed
values from 1772914. We ignored the defective leaf counter and minimum
index for the two event rows. The independently printed cell records
identify the same cell. No new snapshots or backups were produced.

[Grammar 1774093](../peak_parent_hllc_budget_1774093/budget.json) checked
the event using decimal arithmetic on the printed values. In code units
the initial thermal energy density was 5.99947e-15, about 731497 times
the primitive floor. The flux update changed the total energy density
by −1.16036e-13 and the kinetic component by −5.77067e-14. Their difference
drove the thermal component to −5.23294e-14. The next gravity kick added
3.21326e-13 to both total and kinetic energy, leaving the thermal deficit
unchanged. The deficit is far larger than the roundoff tolerance.

Replacing the work with the old momentum estimate while holding fluxes
fixed gives −5.21632e-14. This excludes that local correction alone as
a remedy. Second-order face reconstruction already uses gravity, so the
test does not exclude gravity from the transport error. A run that
changes fluxes or time step must be checked independently. No floor
or rescue change is authorized by this result.
