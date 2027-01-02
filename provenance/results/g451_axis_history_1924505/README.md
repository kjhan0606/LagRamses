# Does the local compression persist from redshift 39 to 29?

In the [earlier paired measurement](../g451_rms_flow_1924477/deformation/rates.json)
one principal rate was negative at 38 ΛCDM centres at redshift 39.
The signal disappeared when the difference offset grew from one to
two or four cells. The volume expanded at every sampled centre in
both runs. We will repeat the measurement at redshift 29 before
interpreting the short scale signal.

The [analysis](../../tools/g451_axis_history.py) reads the two pairs
of verified checkpoints. The code uses the same 2,014 parents and
requires complete velocity differences at all three offsets in both
models. First the script must recover the earlier centre count and
the minimum principal rates, minimum trace and numbers of negative
rates at each offset. Then the analysis compares the two epochs on
the intersection of the eligible comoving cells.

For each separation we count cells with a negative principal rate,
a negative trace, and three negative principal rates. We also require
each condition separately across all three offsets. In the compact
list of positions with a negative principal rate at a one-cell offset
at redshift 39, a missing measurement at redshift 29 remains null.
The three entries at each epoch refer to offsets of one, two and
four cells. The bit values 1, 2 and 4 encode the three conditions.
A coincidence does not require the same direction of compression
or the same gas parcel at the two epochs.

[Grammar job 1924505](submission.txt) depends on 1924440 and uses
one CPU, 12 GiB and up to 15 minutes. The forecast job 1924504 was
a test of the resource request. The [aperture study](../g451_rms_flow_1924477/)
uses different spatial coverage. Both analyses can proceed after the
two writers and the peak search finish. Neither one delays production
or creates snapshots. At submission the four [software tests](tests.log)
had passed and the measurement was pending.
