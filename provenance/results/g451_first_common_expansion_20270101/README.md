# Proper gas expansion at the first common G451 epoch

The common-output analysis uses the verified Friedmann parameters of each
checkpoint. The report gives the mean proper radial velocity divided
by the local Hubble velocity. The signed inward gravitational acceleration
relative to the tagged gas peak includes the homogeneous background
term. The reported force-equivalent speed uses the peculiar acceleration.
The common resolved radii require every sample to lie outside the
central AMR cell and the ring radius to span at least two of the largest
sampled cells. Dominant azimuthal streaming also requires the mean
rotation speed to exceed the proper radial rms and the azimuthal
dispersion on neighbouring rings.

We replayed the archived L12 outputs at redshift 84.47098 from
[Grammar analysis 1914634](../g451_l13_report_replay_1914634). The
[header record](archived_l12_headers.json) gives the values and
checksums from runs 1801900 and 1801899. The
[ring measurements](archived_l12_rings.psv) use the tagged gas peak
in each zoom and the same four radii of 1, 2, 4, and 8 proper kpc.

| Model | Mean proper radial velocity in units of HR | Signed inward gravitational acceleration in units of H²R |
| --- | ---: | ---: |
| ΛCDM | 0.87795–0.97188 | 0.54829–0.70657 |
| QUMOND | 1.000244–1.000247 | 0.49816–0.49837 |

The outward QUMOND peculiar acceleration offsets 0.32 to 0.36 per
cent of the inward background term on the four rings. Both L12 runs
were pre-stellar and had no resolved interval with dominant azimuthal
streaming. The measurements establish an expanding gas flow at the
first comparison epoch.

To reproduce the table, take the tagged ring profiles from the
archived report. Evaluate the background with
[expansion_kinematics](../../tools/ramses_snapshot_units.py) and
pass the two returned coefficients to
[gas_at_tagged_peak](../../tools/g451_l13_common_status.py).
The analysis revision is 7b62f8e1d154f3fcd6bea40f13dc4932c7c61a65.
A set of 100 regression tests passed, including the common-output
checks in the isolated configuration used by the batch script.

Grammar status observer 1918572 waits for L13 writers 1915476 and
1915477 and their read-only report 1915482. The observer replaced
pending job 1918458 after verification of the batch script and
dependencies. The same observer reports the archived-run timings
and can retry the first checkpoint analysis once if Slurm interrupts
the report. The live registration is recorded in [slurm.psv](slurm.psv).
