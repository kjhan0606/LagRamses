# QUMOND restart with the G451 production executable

[Job 1924549](accounting.psv) passed the same strict comparison that
failed in [1924511](../g451_qdirect_capture_1924511/) and
[1924531](../g451_qdirect_capture_1924531/). The first correction avoided
a cloud rebuild when the group search found no merger. The second restored
the ordinary update of each unmerged black hole outside the capture pass.
MPI ranks must agree on the number of groups. A genuine capture can only
take place after the original bodies have deposited feedback.

The [original executable](original.sha256) is the one used for the
[G451 output at redshift 29](../g451_z29_q_1913546/). All four tests
used the same step 4 checkpoint from a small periodic gas box. Its 33
stars and two black holes belong to the test. The production zoom had
no stellar particles or black holes at redshift 29.

## What the comparison establishes

The [updated executable](artifacts.sha256) gave the same 250 datasets
as the original at step 8, both with capture [disabled](guarded-comparison.json)
and [enabled](promoted-comparison.json). Both controls also reproduced
the same 32 stellar births, accretion totals and AGN energies. The
[largest absolute mass drift](result.json) was 8.88 × 10⁻¹⁶ in code
units. The first rank owned 44 octs. Its header now records that count
instead of 127. Enabling capture also changes the source flag from
127 to 255. The other header attributes agree.

The [fourth test](forced.nml) used twice the cell radius and disabled the
velocity criterion. It produced one capture after feedback at step 4.
The remnant had ID 1. All 33 original stars survived among the 41 at
step 5. This case exercises the numerical update. It does not predict
a physical merger rate.

The existing production controller still expects mode 127 and the
original binary. A transition requires checking the new reader against
a real zoom output, including the selected restart capacities and the
mode recorded in all later checkpoint checks. No production input changed.

## Reproduction

Use `python3 -IsB verify.py` here to check all three compact reports.
Each test directory has its own bundle.sha256. The original manifests
refer to the run directories in arguments.txt. After the comparisons,
we checked the [queues](queues.json) and removed [twelve temporary
outputs](removed.tsv), freeing 552,173,568 allocated bytes. The source
checkpoint, code, logs and reports remain available. Additional field
measurements require rerunning the small tests.
