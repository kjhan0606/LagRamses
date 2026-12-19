# Sensitivity to time step at the q_PP star formation thresholds

This is the longer-step counterpart of [1791347](../peak_birth_release_1791347/).
The two calculations target a span of 0.4 in simulation time. Each
uses LLF, slope_type = 9, a common clock for the mesh, a density
threshold of 1, del_star = 200 and eps_star = 0.01. The changes are
the maximum interval (0.05 here versus 0.01) and the planned number
of intervals (8 versus 40).

The L6 control finished eight intervals. The L7 case formed 32
stellar particles through index 3. At index 4, rank 2 reported eight
L7 cells with negative internal energy. Its minimum was −3.112e−7.
The run stopped before reaching the intended endpoint. The same
hierarchy and parameters with a cap of 0.01 completed the interval
and transferred gas into 57 stars. Comparing final counts across
these unequal endpoints would be misleading.

The failure with ordinary star formation parameters rules out the
high efficiency in [1791334](../peak_birth_release_1791334/) as a
necessary condition. A shorter interval passes this particular test.
The random draws for stellar births also depend on step index, so
this comparison cannot identify the individual gas flux responsible
or establish convergence in time. Keep the positivity rejection.
Do not use 0.05 on this dense configuration.
