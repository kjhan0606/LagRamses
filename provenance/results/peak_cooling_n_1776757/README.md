# Matched Newtonian gas cooling replay

Grammar 1776757 completed the first hydro step from z=99 on 47607589
leaves without stars, sinks, regrids, dumps or backups. Jobs 1776760
and 1776761 compared cooling_varmax 4 and 256. The total gas energy
increment was 1.32068e-16 in code units at both settings.

Job 1776767 paired these results with ../peak_cooling_q_1776378.
The difference in heat input between QUMOND and Newtonian gas stayed
the same within the printed precision on all seven levels. At L14 the
difference was +2.46e-25 in both runs. The bound on the change due to
decimal printing is 4e-27. Integration and spatial errors remain.
This controls for cooling settings in one baryon-only step. It does
not test late star formation or compare QUMOND against LCDM.
