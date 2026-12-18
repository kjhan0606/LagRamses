# One frozen cooling failure in the small LCDM disc test

Grammar 1782063 recaptured 1781769 with instrumentation in an isolated copy of
1781639 and periodic dumps suppressed. All printed Main/Fine step lines and
seven failure numbers matched. Preparatory attempts 1782055 and 1782058
failed during compiler command extraction and include resolution. Neither
supplied a measurement. GPFS keeps the captured binary and detailed logs in
/gpfs/kjhan/RAR_QUMOND/runs/astra_disc_cooling_1782063 and the extended
iteration study in sibling astra_disc_cooling_cap_1782104. The inputs and
artifacts manifests refer to those directories.

The step 3 level 5 cell 4912 (32 of 32) used nH=0.01003432183 cm^-3,
T2=T/mu=65175.22047 K, zero metallicity and unit boost. The call at
a=0.03014685265 used the actual table computed at a=0.02720756495.
dt=4.4887265822e14 s equals dtnew times scale_t. With varmax=256 the
500th update reached only 10.16004% of the interval, at T2=9816.221.
The following guard printed failure and STOP returned srun status zero.
The new log test rejected a synthetic missing rank and a nonzero rank
containing the actual error despite rank zero reporting completion.

The original cooling_module.o linked to a scalar driver failed for 1, 2, 4
and 8 equal intervals. Each call reused the captured table, density,
metallicity and boost and passed the new T2 forward. Grammar 1782104 raised
only the limit to 65536 and printed counts in an isolated module copy.
The interpolation, rate derivatives, adaptive internal time increments,
semi-implicit updates and endpoint interpolation stayed unchanged. Results
matched the original object exactly for 16, 256, 8192 and 16384 intervals.

| Intervals | Total iterations | Peak per call | End T2 (K) | Excess over finest |
|---:|---:|---:|---:|---:|
| 1 | 558 | 558 | 7953.4073 | 0.21152% |
| 16 | 565 | 464 | 7954.5179 | 0.22552% |
| 256 | 972 | 68 | 7941.4191 | 0.06048% |
| 65536 | 131072 | 2 | 7936.6371 | 0.000224% |
| 131072 | 262144 | 2 | 7936.6194 | reference |

At varmax=4 one interval completed at T2 about 8626 K, roughly 8.7% higher.
The 500-update cap explains this stop. An optional limit of 1024 would
cover this input. Neither successful completion nor the small change between
the finest two splits establishes accuracy for evolving density, changing UV
tables, metal cooling, feedback or QUMOND. Compare coupled runs at identical
final expansion factor with the pilot expansion-step limit and half that
limit before inferring timestep adequacy. The shorter earlier run never
reached this failure epoch.
