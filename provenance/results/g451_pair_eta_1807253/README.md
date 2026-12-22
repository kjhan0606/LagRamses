# G451 first common snapshot and follow-up

G451 is the priority for the Paper IV galaxy comparison. Grammar job
1807256 depends on successful completion of the first ΛCDM output
(1801900), which uses the scale factor from QUMOND job 1801899.
The timing job checks both verified run summaries and uses the recorded
coarse step and scale factor at the saved snapshot. It reads the host
execution times and supercomoving times for the final 4 and 12 complete
intervals through that snapshot. It integrates each background clock to
the requested redshift and reports the remaining run hours using each
measured rate. The two extrapolations express sensitivity to the chosen
window. Waiting for allocation, future changes in refinement, and
formation of a resolved rotating galaxy require separate assessment.

The recorded forecast in this directory used independent control runs.
Both outputs have a = 0.01169987779. Their saved coarse steps were 160
in QUMOND and 175 in ΛCDM. Grammar 1807253 completed this test.
The live G451 forecast will be in
`/gpfs/kjhan/RAR_QUMOND/analysis/g451_pair_eta_1807256/forecast.json`.
The [three-target status](../zoom_candidate_profiles_1807172/) describes
the existing profile job, physical rings and target correspondence.
Use measured timing and the actual stellar and gas properties to decide
the next common epoch after the scheduled z = 39 outputs. Compare the
galaxies over radii resolved in both models once the rotating progenitors
of the selected region are identifiable.
