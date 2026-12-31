# G451 gas controls before the four imposed directions

Grammar completed job 1909404 at 14:19:23 KST on 31 December 2026. It used one CPU and reread the existing HDF5 files. It did not run the simulation executable or write any new snapshot. The [output policy](policy.json) describes the proposed one-step pilot.

The two original solutions agree on 321 gravity evaluation times through the endpoint at step 160, redshift 84.470978. Each has 48,444,026 leaves and zero particles, stars and sinks. The [measurements](controls.json) give a fractional change in gas mass of −0.000137648294 in QUMOND and −0.000032311580 in its Newtonian baryon control. Their difference reproduces [the original measurement](../g451_curvature_1908099/response.json) within 2 × 10⁻¹⁴. Both simulations use the same expansion history and gas initial conditions. ΛCDM belongs to the separate two-cosmology zoom comparison.

The four decks differ from the original QUMOND input only in the three components of g_ext_mond. We checked that all vectors have the same magnitude and that the two axes are perpendicular to each other and to the initial mean field. The static calculation predicts a difference between the sign averages of +7.65998 × 10⁻⁶. The new gas evolution must measure the corresponding difference independently of this prediction. See the [design](../../g451_direction.md) and the [runner](job.sbatch).

## Slurm sequence

We verified the staged inputs and the successful completion of 1909404 before submitting the pilot on 31 December at 14:20 KST. The five submitted scripts agreed byte for byte with revision `ff3572f60d739e7f0d238b041407875f90d815d0`. Slurm released the held pilot after all four dependencies were in place.

| Job | Direction | Prerequisite | New snapshots |
| --- | --- | --- | ---: |
| 1909414 | +e1, one update | Verified controls 1909404 checked at submission | 0 |
| 1909415 | +e1 | afterok 1909414 | 1 |
| 1909416 | +e2 | afterok 1909415 | 1 |
| 1909417 | −e1 | afterok 1909416 | 1 |
| 1909418 | −e2 and final comparison | afterok 1909417 | 1 |

Each run uses 16 ranks with 20 GiB per rank on shared nodes. The pilot has one hour and each integration has 16 hours. The expected four dumps sum to 43,359,801,792 bytes. At submission 31,192,501,977,088 bytes were free. There are no periodic backups. Each integration uses its own copy of the pilot's checked direction deck. All four read the same original gas. No simulation restarts from a different direction.

The pilot path is `/gpfs/kjhan/RAR_QUMOND/runs/g451_direction_pilot_1909414/effective.nml`. For each full evolution the directory name is `g451_direction_<label>_<job>` with labels p1, p2, m1 and m2 in row order. Job 1909418 will assemble the four measurements into `contrast.json` only after the earlier measurements and its own output pass their checks. Submission does not establish the result.
