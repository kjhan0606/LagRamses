# Local gas peaks at redshift 39 in G451

[Job 1924435](account.psv) read the two verified simulations and finished
in 73 seconds. Removing the restriction to gas above the cosmic mean
revealed 124 additional ΛCDM peaks and no additional QUMOND peaks.
The [catalogue](peaks.json.gz) contains all strict local maxima in each
searchable region. The two simulations share 8,226,318 eligible centres
among 8,253,440 level-12 cells in the parent region.

| Within the common region | ΛCDM | Baryon-only QUMOND |
| --- | ---: | ---: |
| Maximum smoothed density in units of each cosmic gas mean | 2.84170 | 0.99180 |
| Smoothed cells above that mean | 4,598,864 | 0 |
| Strict local maxima with density above that mean | 1,740 | 0 |
| Strict local maxima at any density | 1,864 | 0 |
| Slower expansion than the background at both radii | 1,620 | No centres |
| Proper contraction at both radii | 0 | No centres |

In ΛCDM the smallest expansion rates in units of H were 0.2663
within 0.452 proper kpc and 0.4294 within 0.904 proper kpc. Each
minimum refers to the full sample at that radius. No peak showed
net contraction in either aperture. The saved gas density and
momentum determine this measurement. The saved ΛCDM potential may
lag the fluid and does not enter the velocity estimate.

In QUMOND the continuum of gas still has a largest value within the
selected region. No eligible centre exceeds all its neighbours under
the [specified smoothing and coverage rules](../README.md).
Consequently a rate evaluated at a QUMOND peak is undefined. Neither
the absence of peaks nor the missing rates exclude contracting gas
at other positions. Both simulations have zero stellar births and sinks.
Their elapsed times since redshift 99 are 50.91 and 128.69 Myr respectively.
The comparison at the same scale factor also includes different
initial density fields, background histories and matter contents.

Run `python3 -IsB verify.py` to reproduce the catalogue counts and check
the original artifact digests. The input and parent manifests were
verified in `/gpfs/kjhan/RAR_QUMOND/analysis/g451_local_gas_1924435`.
The two snapshot identities were unchanged. No snapshots or backups
were produced. Job 1924440 now waits only for the two redshift 29 writers.
