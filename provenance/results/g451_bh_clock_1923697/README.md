# Black hole growth between saved states in the G451 restart tests

[Job 1923697](accounting.psv) identified the source of the failed
comparison in [test 1923418](../g451_original_capacity_1923418/).
The two ΛCDM runs agree on all 2,109 recorded accretion events
in the saved interval. The next 2,109 events differ. All occur
at the time of the final output, after the code wrote the state.
Both QUMOND runs agree on all 16,872 events. The counts refer to
cloud samples around existing black holes in small test boxes.
The G451 cosmological zooms have yet to form black holes.

## Which events belong to the snapshot?

The [ΛCDM step](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/amr_step.jaehyun.f90#L361)
writes the state before feedback and the next call to
[grow_bondi](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/amr_step.jaehyun.f90#L853).
For a restart from step 4 to 5 the mass change in the file
comes from step 4. Summing the two steps would overestimate
the net gain by **3.5771%**. The [pre-feedback state](agn.jsonl)
at step 5 independently matches the step 4 gain to a relative
tolerance of 1e-13. The two estimates of the additional net
gain at step 5 differ by 1.20e-15 in relative terms. The cause
of the small floating point differences remains undetermined.

In [QUMOND](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/qumond_composite_runtime.f90#L850)
the code accretes mass and applies feedback before the next
CSV entry. Feedback resets the Bondi supply counter. All eight
entries in column nine of the [CSV](q.end.csv) are zero even
though both black holes grew. The log records the completed
step number. Events from steps 4 through 7 explain the mass
changes at steps 5 through 8.

## Independent masses

The [CSV writer](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/cuRamses/adaptive_loop.jaehyun.f90#L268)
uses 1.98892e33 g per solar mass. The [AGN writer](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/sink_particle.kjhan.f90#L2388)
uses 1.98847e33 g, as does the G451 snapshot analysis. For example,
the same final ΛCDM mass of 1,917,257.52 solar masses gives
1,916,823.74 in CSV units, printed as 1,916,824. The conversion
accounts for the offset between formats. Both capacities use
the same conversion.

| Test and sink ID | Net growth in solar masses | Expected CSV change | Measured CSV change | Rounding bound |
| --- | ---: | ---: | ---: | ---: |
| ΛCDM 1 | 12,147.57 | 12,144.820 | 12,145 | 1 |
| QUMOND 1 | 2,248.41 | 2,247.899 | 2,247.9 | 0.1 |
| QUMOND 2 | 2,237.98 | 2,237.473 | 2,237.5 | 0.1 |

The [measurement](intervals.json) pairs records by rank and
order and checks radiated energy and net mass for each event.
We used the unit density and length in the output metadata.
For each consecutive pair of CSV entries, the sum of the two
half units in the last printed place bounds the rounding error.
All nine changes agree in both runs. No simulation settings or
acceptance criteria changed. The original whole-log check still
fails. A separate check of the HDF5 fields is required.

We checked the [ΛCDM](l.objects) and [QUMOND](q.objects) objects
against builds 1791971 and 1793072 from revision 057190887c and
the linked builds 1897471 and 1897171, respectively. The
[compact check](verify.py) replays the net growth calculation
from the step sums and the three independent mass histories.
Individual event comparisons require the original rank logs.
The Grammar calculation used no snapshots and wrote none.

```bash
sha256sum --strict -c artifacts.sha256 bundle.sha256
python3 -IsB verify.py | cmp - verified.txt
```
