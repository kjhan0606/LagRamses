# Repeating the matched G451 comparison

Grammar job 1919415 follows the original registrar 1919301 and uses
revision faaa5a044dd8229e4437ed72875e81e89e0940f5. It supersedes the
waiting observer 1919371, which had zero runtime when it was cancelled.
The production jobs and the other dependencies were verified at the
replacement. [Binding](binding.json), [accounting](accounting.psv),
[before](before.tsv) and [after](after.tsv).

When a verified comparison finds no clean common acceleration interval,
the workflow follows the next L13 plan and looks for the next eligible
projected pair. The L12 control advances from the previous verified
matched epoch. A late L12 pair can start from an existing LLF checkpoint
at redshift 39 or later. Each intermediate restart keeps the same
source epoch in its record. If the initial candidate was at redshift 49,
the workflow uses the already registered redshift-39 plan.

The 109 regression tests cover previously accepted checkpoints and
the new restart paths. Isolated scheduler fixtures checked the order
of the resumed L13 plan, the L12 registration and the joint observer.
A separate fixture exercised advance from a verified L12 redshift-39
output to redshift 24 through a time-limited intermediate checkpoint.
The calculation was represented by synthetic receipts in these tests.
Both production writers were still pending at registration. The
[provisional first-output forecast](../g451_joint_resume_1919371/forecast.json)
remained January 3 at 23:51 KST.
