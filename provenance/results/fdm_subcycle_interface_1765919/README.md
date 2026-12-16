# Matched HJM–wave force history with and without subcycling

Grammar 1765919 compared the synchronous and two-step HJM–wave
schedules using the same binary, initial conditions, fixed L6–L7
patch, and CN tolerance of 1e-13. Both completed four parent steps
to scale factor 0.0101. The fine wave took four or eight actual
steps, respectively. The job wrote the initial and final snapshot
of each new HJM arm and reused the all-wave and uniform controls.

The analysis reconstructs the force on a common 128³ grid and
subtracts each run's initial force. The RMS of the subcycle minus
synchronous force-change vector, divided by the synchronous
force-change RMS in each region, is:

| Region | Difference in force change |
| --- | ---: |
| Fine interior | 0.317 per cent |
| Fine interface | 1.455 per cent |
| Coarse interface | 4.077 per cent |
| Coarse exterior | 0.0175 per cent |

Keeping Fourier radii up to eight reduces the fine-interface
difference to 0.774 per cent. The total gas and wave mass drift is
within 4.5e-16 in relative units. The wave mass accumulated inside
the refined patch is 1.73209e-7 code units with subcycling and
2.05076e-7 with synchronous steps, a 15.5 per cent difference in the
regional increment. This is a comparison of two numerical schedules,
as both the temporal boundary predictor and the wave integration
steps change. Neither result supplies the error relative to a
converged solution. [Measured fields](interface.json).
