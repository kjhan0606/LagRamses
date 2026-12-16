# Group 480 pre-collapse extension through the scheduled remap

Grammar 1763181 at 4c2cfa22 replayed the [two-step HLLC history](../g480_thermal_1763124/README.md) using its existing log. The audit matches the archived JSON. The [summary](replay/summary.json) covers 142,713,632 cell updates and 6.20230679 Myr. Integrated proper time exceeds the analytic reference by 5.31 ppm. The largest absolute thermal discrepancy divided by gross heating plus cooling is 6.74 × 10⁻⁹ or less across both whole-domain steps. This is a replay, with no new evolution.

Grammar job 1763185 uses the [same configuration](zoom/effective.nml) with only nstepmax changed from 2 to 12. Its effective path is /gpfs/kjhan/RAR_QUMOND/runs/g480_twelve_1763185/zoom/effective.nml. The [runner](../../tools/g480_twelve.sbatch) checks the binary and stellar tables, primordial scalar files and GRAFIC inputs before execution. Eight CPU ranks share 192 GiB for at most three hours. The schedule has noutput = 1 with aout = 1.1 beyond this test, tout = 10¹⁰⁰ and both periodic intervals at 10⁹. No dumps or backups are expected. Allow 256 MiB for support files with 174 TiB free at submission.

The [audit](../../tools/g480_twelve.py) compares the first two synchronized inventories and thermal calls against the prior run, then checks the full history including the step 10 remap interval. A first stellar birth requires separate review. This test cannot constrain feedback-generated cores or late galaxy slopes. Sinks and AGN remain off during this diagnostic.

Verify with `sha256sum -c inputs.sha256 artifacts.sha256`.
