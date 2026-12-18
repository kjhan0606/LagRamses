# Tested dwarf catalogue recovery graph

Grammar 1779588 completed with exit code 0. It executed the actual
seven-job router submission block against a fake Slurm client. The test
checked all job IDs, argument order and dependencies, the absence of
node-count and exclusive directives, and the preservation of submitted
IDs when the fourth submission failed or returned an invalid ID. No
real jobs were submitted by the test.

The corrected router 1779601 waits for the conditional parent
continuation 1779513 and termination of the original catalogue 1774171.
The completed graph and manifest tests were checked by marker and hash
before submission. The job uses source revision
152247add06594a02c0d6f481798e0562577f263. It does not duplicate a
verified existing catalogue and it refuses ambiguous or user-cancelled
cases. A durable lock and a per-job receipt protect partial submission.

The first attempt to submit the corrected router named already completed
short tests as Slurm dependencies. Slurm rejected the submission because
the completed jobs were no longer available for that dependency. No
existing job changed. The successful submission used the verified test
receipts and only the two still-live dependencies. The agent then
cancelled its own superseded router 1779572 after checking for dependent
jobs. It did not cancel the original parent, catalogue or continuation.

The router is pending. Test completion does not imply the parent has
reached z=0 or that a catalogue or galaxy has been produced.

On 2026-12-19, `scontrol -dd show job 1774171` reported
`KillOInInvalidDependent=Yes` while the catalogue was pending on
`afterok:1774170`. The scheduler setting permits the original catalogue
to terminate if the parent times out, allowing the router's `afterany`
dependency to resolve. The timeout and recovery path remain untested on
this parent until a terminal outcome occurs.
