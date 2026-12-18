# Group 434 Newtonian baryon restart at step 72

Grammar 1774967 read the step 72 checkpoint from 1766352 and completed
step 73 with dt = 0.085. All 72,006,460 leaves survived. The saved and
restored RMS forces were 2.503309244227579e-8 and 2.503309244227739e-8.
The two Newtonian solves used 150 and 96 iterations with relative residuals
below 1e-9. There were no MOND iterations, new stars, sinks or new snapshots.

The original output_policy.txt first line hard-coded QUMOND. The continuation
line and effective.nml identify Newtonian gravity with baryons alone
(use_mond=.false., omega_m=omega_b). Future jobs use the checked switch
for both labels. Job 1774968 was submitted before this reporting correction.
This control isolates the change in gravity at fixed baryonic initial conditions.
A separate LCDM run includes dark matter.

Verify archived.sha256 here. The original artifacts.sha256 covers all ranks
in /gpfs/kjhan/RAR_QUMOND/runs/qumond_g434_sources_1774967 on Grammar.
Only rank zero is reproduced here, compressed. The registered radial analysis
1775589 depends on the three-field comparison 1775508 after 1774968.
