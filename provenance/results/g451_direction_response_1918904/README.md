# Gas transport in Group 451 under one imposed field

Grammar job 1918904 compared two gas snapshots at redshift 84.471.
The [control](controls.json) used zero external field. The [second
run](measurement.json) imposed the positive first direction from the
[four prescribed orientations](../../g451_direction.md). Both runs
started at redshift 99 and used 321 force evaluations over 11.57 Myr.
The imposed Newtonian acceleration had a constant physical magnitude
of 0.00094754 times a0. The experiment probes the QUMOND flux in
one realization. The amplitude was chosen from the initial mean
acceleration in Group 451.

We measured f as the fractional change in gas mass inside the original
2,015 cells. The [response](response.json) is f with the field minus
f without the field. The [initial forces](curvature.json) predict the
response from the difference between full.plus_e1 and full.base.

| Quantity | Value |
| --- | ---: |
| f without an imposed field | −1.37648 × 10⁻⁴ |
| f with the imposed field | −1.09001 × 10⁻⁴ |
| Measured response | +2.86472 × 10⁻⁵ |
| Predicted response | +3.32131 × 10⁻⁵ |

The imposed field reduced the net loss by 20.8% of the loss in the
control. The initial prediction exceeded the measured response by 15.9%.
With a tolerance of 0.05 spatial standard deviations in both initial gas
density and net inflow per unit gas mass, 253,197 of 302,137 matched
volumes showed a positive response. The prediction gave the correct
sign in 298,226 volumes. A positive response means a larger final mass
than in the control. Gas can still leave the volume on balance.

The translated volumes overlap and share large scale modes. A single
orientation leaves the angular dependence undetermined. The calculation
ends before star formation and gives no galactic rotation curve.

The [Slurm record](accounting.psv) reports exit code zero. The job
verified both source snapshots. We verified the output and input
manifests on Grammar and compared the scripts with the recorded
[revision](revision.txt). The input manifest refers to the original
working directory on Grammar. To check the compact archive locally,
run `sha256sum -c local.sha256` in the archive directory.
