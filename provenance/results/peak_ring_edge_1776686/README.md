# Nonconvergence of the 35 pc smooth reference

Grammar 1776686 stopped on the first of four configurations. The
Newtonian solve took 174 iterations on 2,995,672 leaves. The second
solve failed. Its final residual and iteration count were not logged.
The archive holds no valid 35 pc curve. Job 1776687 was cancelled by
dependency. The 71 pc results in 1776649 do not establish convergence
at 35 pc. The original input manifest was checked on Grammar.

An isolated diagnostic build in 1776884 stopped before execution when
the script found four restart arguments instead of the intended two.
The script now selects the two fixed-epoch calls by their iteration
arguments. The diagnostic logs GMRES residual estimates every twenty
iterations and the recomputed residual after each cycle. The restart
length is 160 instead of 40. Both solves must still meet 1e-9 with at
most 1200 iterations. The production solver source is unchanged.
