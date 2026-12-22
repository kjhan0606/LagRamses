# Grammar queue restricted to G451

On 2026-12-22 at 19:27 KST the operator instructed us to preserve
running jobs and retain only G451 work in the pending RAR queue.

The initial scheduler listing contained 120 RAR jobs. We preserved
the running 100 cMpc/h QUMOND control 1793734 and all 19 jobs for
the G451 zoom, including its first paired output, measured timing
forecast, gas report, continuation and stellar census. The pending
joint G434/G451 age comparison requires G434 and was removed along
with the other non-G451 pending jobs.

We checked the dependency closure of jobs outside the cancellation
set and saved the submitted commands before cancellation. Slurm
confirmed cancellation of exactly 100 pending jobs. At 19:28 KST the
RAR queue contained only the running control and the 19 G451 jobs,
with no failed dependency among the retained jobs. QUMOND 1801899 had
a scheduler start estimate of 2026-12-23 23:12:45 KST. Its estimate can
change as the scheduler reallocates resources. The cancellation was
restricted to the selected pending RAR jobs of kjhan. No simulation
output was deleted.

Preserve the current G451 priority and defer the cancelled branches
until the operator requests them. The separate local archive at
/home/kjhan/BackUP/rar/provenance/grammar_g451_queue_20261222_1927
contains the submission records and any scripts originally submitted
through standard input. The tables here list the cancelled and
preserved job IDs.
