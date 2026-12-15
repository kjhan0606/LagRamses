# Group 434 particle ancestry diagnostic

Grammar 1752223 failed to compile because the local variable prev
conflicted with the AMR array. Build 1752249 used rar_prior_slot,
completed in 174 seconds and passed both manifest checks. No solver
was run by the build. Payload manifest SHA256 is
d633c2afb83b83f92573d96148db90f37f778475d83aadad040fb714b53ec8d9.

The isolated source uses the same phase and CIC additions as 1751717.
The extra read-only code in diag_eint.f90 follows particle lists at
base cooling. See [the census design](../../g434_cic_trace.md).
Job 1752272 requests a replay of 1751862 with this diagnostic using
runner b173d050cff2aaa01cbccb76198b591c41791d0d and --tree.
