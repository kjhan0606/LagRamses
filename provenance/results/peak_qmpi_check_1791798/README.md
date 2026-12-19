# Why the centered MPI comparison missed two limits

Grammar 1791798 reproduced both fields.json and summary.json from
[1791789](../peak_qmpi_check_1791789/) byte for byte. The original
conservation tests still fail. The independent measurements in
precision.json locate the discrepancies.

- The 70 nonzero cell updates on the continuous branch and 29 in
  the overlapping replay agree exactly with binary64 addition for
  all 19 gas fields. The largest error was half a spacing between
  adjacent values. At step 194 the first enriched source asked for
  2.3777359e-4 solar masses of H and 7.8705070e-5 of He. The changes
  were 2.3806564e-4 and 7.8554799e-5. The cell spacings correspond
  to 6.86e-7 and 3.43e-7 solar masses. The difference matters when
  taking the ratio to such a small increment. The test gives no
  long-term bound on the accumulation of these errors.
- On the resumed branch at step 197 the global x momentum changed
  by 9.234035455672977e-14 code units. Each rank separately summed
  the owned leaves in extended precision before and after feedback.
  After combining those totals the difference from the sum of local
  changes was 7.33e-40. The source request was 9.234035452963267e-14.
  The discrepancy relative to the requested value used 0.217 per cent
  of the original error allowance. The older double precision
  total missed the tolerance. The wide measurement covers only
  the final ten steps and their three-step replay, all local receivers.
- The young enriched stars drew only from winds. The cumulative
  differences already contain the mass unassigned to the eleven
  elements. The first return of ID 94 contained 2.639e-7 solar
  masses of unassigned material and 3.879e-15 of tracked heavy
  elements. Direct integration of the table reproduces this residual.
  The 500 solar mass node contributed 2.633e-7 solar masses of it.
  This node is a point in the population integral.
  The stellar particle represents 7.724e7 solar masses.

See the [common table measurement](../peak_wind_inventory_1791805/).
No changes to yields, thresholds or the hydrodynamic update were
made to obtain this result.
