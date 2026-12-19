# Restart agrees on stellar progress but fails two accounting tests

Grammar 1791789 measured the original 1791776 trajectory and the
[1791784 continuation](../peak_qmpi_1791784/). See fields.json for the
three checkpoints and summary.json for the individual returns.
The measurement completed. **Conservation failed.**

The 95 pre-existing stars kept their binary64 abundances and progress.
The first analysis (1791785) incorrectly demanded that ID 96, formed
after the split, inherit the exact abundance of the other trajectory.
Each branch instead passed the exact donor, particle and lookup checks
against its own gas. The two birth fractions differ by about 1.84e-13
in relative terms. Their enrichment classification agrees.

The first three summaries count primordial events only. Seven pristine
stars made 21 positive returns on ranks 1 and 4 over the replay.
Their deposited mass and source heat agree across runs. ID 94 started
returning mass before the checkpoint and continued after it. The
element requests and per-ID age progress were checked separately.
All observed positive returns used local receivers.

The second analysis (1791787) stopped at the global x momentum check.
The final measurement reports failures with the original limits.
At step 197 the change in x momentum differs from the accumulated
receipts by 1.284e-20 in code units, versus 1.251e-20 allowed.
In the first return from ID 94, H and He miss the element criterion
of 1e-8. The larger relative discrepancy is 0.00191.
Cancellation is plausible. Verify this with pre- and post-update
cell values and compensated global sums before changing any limit.

That first event also adds 2.64e-7 solar masses to the total metal
field, compared with 3.88e-15 in the individually tracked heavy
elements. The table convention counts returned material outside
the eleven tracked elements as metals. Audit the residual of the
cumulative return and H and He yields before interpreting this
difference. The passive abundance shift alone is only 3.17e-15
solar masses. These data do not calibrate the table floor or
demonstrate a physical transition at nonzero metallicity.
