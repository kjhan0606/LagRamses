# Resource retry for the first G451 common-output report

Grammar observer 1918458 follows the native ΛCDM and QUMOND writers
1915476 and 1915477 and the read-only report 1915482. It replaces
observer 1917914 with the same afterany dependencies. The native
output schedule and the first report's 12 GiB, 30 minute request
were preserved.

If both writers finish and seal their outputs, the observer can
retry an interrupted read-only report once. A time limit failure
allows 60 minutes at 12 GiB. An out-of-memory failure allows 24 GiB
for 30 minutes. A node failure, boot failure or preemption uses the
original report resources. The new report runs the registered
analysis and hashes the same native files before measuring the
stars and gas. Failure of a writer or an unverified checkpoint
prevents an automatic report retry.

Ten Python tests passed. The [scheduler fixture](fixture.txt)
checked the exact resource requests, the status dependency, refusal
of a rejected preflight, and duplicate suppression. Grammar
accepted the observer and both resource configurations in submission
checks. The first held submission 1918449 was cancelled during the
swap when Slurm briefly displayed no pending reason immediately after
release. We verified its cancellation and checked the dependency
and released priority on the new submission before cancelling the
previous observer.

The full scheduler and spooled-script receipts are in
/gpfs/kjhan/RAR_QUMOND/analysis/g451_l13_report_budget_retry_b8k1N2ZI.
