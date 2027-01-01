# Black hole accretion in the original G451 restart tests

[Grammar job 1923418](../g451_original_capacity_1923418/) failed a
strict comparison of the two ΛCDM accretion logs. Both restarts used
the same executable and 16 MPI ranks. The run-time environment files
match. Only the number of black hole slots changed from 8 to 2,000 in
the effective inputs. The [pre-feedback record](coarse.jsonl) for
black hole 1 at step 5 agrees byte for byte. The matching coarse record
alone cannot exclude cancellation of individual differences.

The ΛCDM build reused the sink object from build 1791971. We checked
the object against the copy in build 1897471 and compared the source
against [the compiled revision](https://github.com/kjhan0606/LagRamses/blob/057190887c8c7136747de8c7921b309fee187268/patch/lagRamses/sink_particle.kjhan.f90#L4916-L4918).
Columns 8, 9 and 11 after the tag give gross mass, net mass and radiated
energy. For 18 hydrodynamic variables, columns 12–47 hold the gas states
before and after the event and columns 48–50 give the transferred
momentum. The QUMOND logs contain 19 variables.

Job 1923570 reads only the saved logs and inputs. The [analysis](../../tools/g451_bh_sums.py)
pairs events in their recorded order on each MPI rank. It groups both
refinement levels by black hole and time step. A group must contain
2,109 events. For each quantity the signed change sums the differences
between the expanded and control runs. The sum of absolute changes
bounds the size of the discrepancy before cancellation. The denominator
is the sum of the absolute control values. Each local spacing uses the
larger of the two floating-point spacings. The [unit tests](tests.txt)
include exact cancellation and unequal contributions too small to change
the rounded total.

The job writes a compact report under
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_bh_sums_1923570`.
The [separate snapshot check](../g451_original_capacity_1923418/check.sbatch)
remains necessary. Neither test changes the production acceptance criteria.
