# L8 gas positivity failure

Grammar 1756061 completed seven steps. During the eighth, the first
negative energy diagnostic occurs at Godunov synchronization on L8.
43 cells have nonpositive internal energy, with a minimum of -1.506e-6
in code units. Cooling reports the same minimum and count. The composite
solver rejected the state. The executable returned zero, but the batch
checks failed and dependent analysis 1756077 was cancelled. There is no
valid eighth-step force measurement. The first diagnostic stage alone
does not identify the origin of the failure.

The site analysis is restricted to steps 3 through 5 and records the
failed log digest. Treat this as a diagnostic of the trajectory before
failure. Grammar 1756109 repeats the interval with 16 synchronized steps
of 0.025 in a separate directory using runner 214334a. The namelist is
/gpfs/kjhan/RAR_QUMOND/runs/qumond_l8_half_from_1756061/l8/seed/effective.nml.
Only nstepmax changed. The output policy is unchanged with zero scheduled
dumps and backups. The same executable and strict energy checks apply.
A change in step count can also change the stochastic stellar history.
