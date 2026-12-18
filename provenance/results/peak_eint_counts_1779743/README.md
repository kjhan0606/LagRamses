# Direct detections of negative internal energy before cooling

Grammar 1779743 read the verified logs from all eight MPI ranks in
two fixed 256³ LCDM parent runs. Each godunov+sync record reports a
rank-local count of positive-density leaf cells for which total energy
density minus kinetic energy density was negative. The diagnostic
runs after hydrodynamic transport and gravity synchronization and
before cooling. In the rank 1 log we verified this ordering against
the step markers and the cooling inventory for every alert.

| Updates | Negative cell updates | Fraction of all cell updates | Affected updates |
|---:|---:|---:|---:|
| 7 | 13,710,189 | 11.6742% | 7 |
| 28 | 1,705,063 | 0.3630% | 24 to 28 |

Every rank reported a negative state on each of the seven coarse
updates. The very first update already has 73,232 negative states.
The non-root logs lack time markers and the diagnostic skips clean
steps. For 28 updates the largest number of reports from any rank
gives a lower bound on the number of affected updates. We cannot
assign a global count to each step or count unique positions from
these logs. The output marker verifies the counting procedure only.

These detections precede the temperature limit. They show why the
[aggregate bound](../peak_floor_bound_1779731/) can miss failures
when few cells contribute. Positive snapshot temperatures cannot
certify a physical trajectory. Both runs fail the internal energy
check. The diagnostic alone does not isolate which transport or
gravity operation first creates the problem. Job 1779744 repeats
the scan after the smaller-step run 1779724.
