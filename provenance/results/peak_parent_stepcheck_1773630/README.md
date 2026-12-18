# Early time-step sensitivity in the baryon-only parent

Grammar job 1773630 compared 12 steps at dt = 0.085 (1772914, 1773038)
with 24 at dt = 0.0425 (1773594, 1773595). The code matched time and
expansion factor at each of the 12 epochs. Both QUMOND runs started with
the same rms force. Both Newtonian runs also agreed at initialization.

At z = 96.74787 the QUMOND to Newtonian volume rms force ratio changed
from 9.28818974 to 9.28819119. The relative change was 1.56e-7. The ratio
of total gas energies changed by 4.61e-6. Each individual energy changed
by more than the ratio did (QUMOND -1.65e-5, Newtonian -2.11e-5).

These averages cannot establish cellwise positivity near z = 49. The
failure excerpt comes from the original coarse QUMOND run at step 311.
It lies outside this comparison. Neither branch has CDM. See the
[longer coarse comparison](../peak_parent_stepcheck_1773611).
