# Duration of cooling in the expanding fixed-grid test

Grammar 1752604 ran the same binary, SSP tables, initial fields and
namelists as 1752465, with integrated cooling time and level diagnostics.
The absolute deck paths are in effective_namelist_paths.txt. All three
solvers completed. The batch failed when the Python parser encountered
space-padded positive numbers. Grammar 1752619 rechecked the existing
outputs with the corrected parser and completed. The original failed job
remains separate from audit/COMPLETE. Input and audit manifests passed.
No output or backup directories were created. Each job used one CPU
with an 8 GiB allocation and a 15 minute limit.

Each case followed seven steps from z=49 on fixed L3–5. With integrated
time, the maximum interval discrepancy against independent FRW quadrature
was 0.0592%. The endpoint approximation used 0.3162% more total time
than the integral. All three cases gave 1156 stellar births under each
rule. The total energy lost to cooling decreased by 0.0281% with the
integral. At the last common epoch the volume-weighted RMS acceleration
changes in cm/s² were 5.23e-19 (Newtonian baryons), 1.00e-18 (QUMOND,
external field 0.5 a0) and 1.59e-18 (QUMOND, no external field).

Use integrated intervals in subsequent comparisons. These short tests
do not bound long-term drift, adaptive boundary errors or changes in
galactic rotation curves. The Newtonian control has no CDM.
