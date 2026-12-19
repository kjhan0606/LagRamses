# An uninterrupted age history for all 83 checkpoint stars

Grammar 1791736 compared [1791735](../peak_qmpi_1791735/) with its
continuation from step 192. The comparison joined the local slot
and transaction records to each immutable ID. It required exactly
one interval per existing star per completed step, exact binary64
age continuity including indtab at both ends and a matching step
counter. The star-formation sampler in star_formation.kjhan.f90
uses the cell coordinates, level and step for the random draw.
Two new IDs appeared after restart in both paths with matching
birth steps and masses.

| Measurement | Before checkpoint | Continuous suffix | Restarted suffix |
|---|---:|---:|---:|
| Stellar updates | 7,568 | 676 | 676 |
| Positive returns | 18 | 62 | 62 |
| Distinct returning IDs | 6 | 8 | 8 |
| Returned mass in solar masses | 2,609,106.62 | 11,505,623.92 | 11,505,623.92 |
| Source energy in erg | 4.74975e55 | 2.11734e56 | 2.11734e56 |

IDs 1–6 continued to return mass. IDs 7 and 8 first did so after
the checkpoint. No mass or energy discrepancy was measurable at
the precision of the per-star source logs. The test verified all
11 element receipts per event. It compared the summed deposited
gas variables to the global inventory change after reverse exchange,
before sink updates and cooling. The largest drift in gas plus stellar
mass was 2.22e-15 in box units. The largest normalized difference in
acceleration was 8.13e-15, with identical stellar masses, IDs and
stored progress at step 200.

Every positive transaction occurred on rank 3 (one-based). Each
receiver was owned by the depositing rank. This establishes continuity
in this four-rank test with localized star formation. It leaves
simultaneous returns on multiple ranks and off-rank receipt untested.
The gas stayed pristine at birth for all 85 stellar particles.
No black hole formed.
