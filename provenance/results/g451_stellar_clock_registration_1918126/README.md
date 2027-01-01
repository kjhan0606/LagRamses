# Gravity refresh at the first G451 stellar RAR

The first L13 epoch with a verified common projected rotation curve
selects the ΛCDM snapshot for this diagnostic. The replay uses the
centre, spin axis, bulk velocity, and resolved annuli of the stellar
association in the RAR analysis. It samples the same AMR leaves at
the checkpoint and on both sides of the next gravity solve. The
comparison tests whether the timing of the saved force changes the
inferred circular speed or the gas streaming speed.

Gas and stellar feedback can change the hydro state after the
checkpoint. The analysis measures that change separately from the
gravity kick. It checks the kick against the measured force change
and verifies that the kick preserves internal energy. The replay
uses the [validated force sampling build](../g451_l13_clock_first_1915697/)
from Grammar job 1915621. It advances one step without creating a
snapshot or backup.

Grammar registered job 1918126 at 13:29 KST on 1 January 2027. It
replaces the pending first-RAR registrar 1917854 and waits for 1917849
and 1917853 to succeed. Its spooled script matches source revision
`ae29adf565fa0a5f290cd4b1fa03302276016957`. The writer jobs
1915476 and 1915477 were awaiting priority at registration.
[Slurm accounting](slurm.psv).

Ninety-three scoped tests passed. Simulated Slurm tests verified
selection of the correct checkpoint and native executable, the
one-step output policy, duplicate prevention, and continuation of
the main analysis when the supplemental submission fails. The
registered job still awaits the native outputs.
