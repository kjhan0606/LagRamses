# Native FFT transfer into the refined FDM patch

Grammar 1766145 replayed the first 12 synchronous parent
intervals of the base-64 all-wave and HJM–wave controls.
Both histories used the same initial conditions, physical
mask and accepted gas and FDM intervals. The executable
came from CPU build 1766141 at revision `46fe54ef`.
The extra logging observes the existing FFT amplitude
transfer and does not change the update. Both jobs passed
their checksums and Slurm reported exit 0. The calculation
wrote no snapshots or backups.

The all-wave base FFT updates covered parent cells. It
passes the change in each covered parent's amplitude ratio
to the eight child cells. The diagnostic compares the
mass change expected from the covered parent with the
actual sum of the eight rounded child updates. Boundary
octs have a missing same-level neighbor. Signed mass is
positive for a gain of refined wave mass. The unsigned
FFT value sums absolute changes per child oct per drift.
The unsigned HJM value sums absolute exchanges per fine
boundary face per drift. Their ratio describes the
measured update budgets despite the different partition
used by each numerical prescription.

| Update and region | Octs | Cumulative signed change | Cumulative unsigned change |
| --- | ---: | ---: | ---: |
| FFT, boundary octs | 1352 | −6.6673e-8 | 8.4357e-8 |
| FFT, interior octs | 2744 | +3.0003e-7 | 3.1620e-7 |
| FFT, entire fine patch | 4096 | +2.3336e-7 | 4.0056e-7 |
| HJM, fine boundary face exchange | | +1.4124e-7 | 1.9577e-7 |

The child update agrees with the parent-predicted transfer
to an accumulated absolute mismatch of 3.25e-17 code mass
units across all octs and half-drifts. The summed mismatch
is about 8.1e-11 of the unsigned FFT transfer. The HJM
face exchange closes against fine mass change and parent
credit within 3.27e-10 of unsigned exchange in each measured
half-drift. Both half-drifts within each coarse step
produce comparable FFT transfers over the sequence.
The two half-drift series account for 2.006e-7 and
2.000e-7 of unsigned transfer.

The coarse FFT rescaling therefore supplies a different
spatial and signed update from the HJM fine boundary
transport. About 79 per cent of the unsigned FFT change
comes from inside the patch away from the face-adjacent
octs. The diagnostic establishes the magnitude and
location of the updates. A causal force comparison
requires changing the FFT transfer while retaining a
consistent mass budget.

[Native transfer logs and summaries](transfer.json) and
[the no-snapshot output policy](output_policy.txt).
