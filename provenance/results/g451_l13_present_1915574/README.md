# G451 L13 continuation to the present epoch

The paired sequence now checks redshifts 3, 2, 1 and 0 after
redshift 4 when the preceding pair does not meet the comparison
criteria. Each continuation uses the measured solver clocks and
current memory and filesystem checks. It writes one additional
native checkpoint per model, with an intermediate pair only when
needed to fit the wall-time limit. It writes zero backups.

The terminal run requests the native RAMSES output at \(a=1\).
The analysis tolerates the same alignment roundoff as the existing
checkpoint check. If the redshift-0 samples qualify for comparison,
the analysis can submit the projected rotation measurement. If the
samples do not qualify, the last report records that the sequence
reached the present without a comparable rotation measurement and
submits no further integrations.

Twenty-six unit tests passed. Simulated Slurm sequences exercised
the entire conditional path through redshift zero and the separate
path that finds a usable stellar-frame pair at an earlier output
and registers the projection. These checks cover the restart
ancestry, the endpoint decision and the dependency structure.

Grammar planner 1915574 pins
`e42ecc7e7bdd01fd396fa9a134011a0d6e5c7d89` and waits for
the original L13 checkpoint jobs 1915476 and 1915477. It replaces
pending planner 1915479 after checking both writer dependencies
and the submitted script. The earlier held staging attempt 1915567
was cancelled before release. The first paired report 1915482
and the [notification publisher](../g451_l13_common_watch_1915528/README.md)
use their original submissions.
