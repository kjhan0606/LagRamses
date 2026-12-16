# Group 434 QUMOND first step on two Grammar nodes

Grammar job 1763427 ran eight ranks per node on grammar003 and grammar004.
The single-node control was job 1763310 on grammar066. Both used the same
16-rank executable, effective namelist and staged initial-condition files.
By the end of the step the two calculations report the same scale factor,
total gas mass and RMS acceleration at the recorded precision. Both Poisson
residuals remain below 1e-9. The calculation has no stars or black holes
at either endpoint and writes no restart files.

The Slurm application steps took 35 minutes 52 seconds and 40 minutes
7 seconds, respectively. The two-node step was about 12 per cent slower in
the measured placements. The runs use different hosts, and the comparison
does not isolate the FFT or establish scaling beyond the two placements.
The production-sized checkpoint and restart are separate jobs.
