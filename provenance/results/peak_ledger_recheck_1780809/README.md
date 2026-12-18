# Applied limiter on a synchronized LCDM zoom step

Grammar 1780704 ran the isolated build 1780698 on the L8–L14 zoom
with the same namelist as 1780587. The executable completed. Slurm
reported failure because MPI stage records interrupted multiline
inventory output. The archive preserves the original log and runner.
The first recovery 1780798 lacked the IC links. Job 1780809 verified
the original inputs, moved three diagnostic record types to the end
of a copy, checked equality of sorted lines, and passed all audits.
Rank 6 at L8 had grids but no leaves. Its zero CFL is an empty sample.
Raw binary records remain on Grammar in runs/peak_ledger_run_1780704.

Fine senders recorded the actual proposed flux, coarse state and
coarse coordinates. Receivers measured the change after reverse
exchange minus their local flux contributions before gravity work.
Matching by periodic coordinate gave four subfaces per oriented coarse
face. The comparison covers all 18 components. The error scale sums
the absolute old state and absolute flux contributions per component.
The maximum was 1.354e-15. Cross-rank traffic comprised 9,044 of
1,039,680 subfaces. None triggered limiting on this initial step.
This leaves activation, time subcycling and longer evolution open.

The first L14 MG error was 5.762e-5. The second was 2.404e-4, above
the relative target. The lagRamses solver also accepts squared residual
below 1e-20 times squared total density. No MG failure was logged.
The absolute residual was not printed. The transport audit cannot
certify force accuracy. See also the independent thermal summary 1780814.
