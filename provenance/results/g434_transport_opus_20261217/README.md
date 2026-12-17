# External implementation review of cold-gas transport

On 2026-12-17 the user authorized sending source excerpts and Grammar
diagnostics to external Claude. A text-only request to Claude Opus 5
completed with exit code 0. The reviewer did not execute code or access
the repository. The verbatim response is `review.md`. The exact request
and stderr are retained in the private RAR workspace, not in this public
archive. The request SHA-256 is
`c8fd0839097e2348b4229bc8a92d749682fcb981efad81ce7c97da2b15ad5e42`.

The reviewer recommends treating first-order LLF as a provisional parent
selection tool and not inferring galaxy-scale or ΛCDM–QUMOND physical
differences. The 16-step recovery and force-amplitude agreement do not
prove spatial convergence, low diffusion, tracer completeness, or
long-term positivity. A common transport method and matched comparison
convention need explicit consideration for the two cosmologies. A
forward passive origin tag is not a complete backward Lagrangian map.
Hypersonic cancellation and estimates of dissipation in the response are
hypotheses, not established causes or measurements for this run. The
reviewer saw only the supplied excerpts and diagnostics.

Follow-up checks correct or narrow several suggestions in the report.

- Grammar jobs 1767289, 1767318, and 1767322 use executables with identical
  SHA-256 `e2aaca51c3b2d275f1e99617ce53e96099bf045060550e9f5946583a504b8286`.
  The two 16-step gate namelists differ only in `slope_type=0` versus `9`.
  The gate donor records source revision 668bc7de; the later runner's
  source revision is separate and should not be mistaken for a rebuild.
- Job 1767322 has an explicit `noutput=1`, `aout=0.05` schedule for one
  target snapshot, not the gate's `aout=1.1` schedule. Periodic output and
  backup are disabled with large intervals. A scheduled snapshot is not
  evidence of successful completion or a usable output.
- All 16 rank logs in the first-order gate report zero native particles
  at the first post-restart endpoint. The archived summary separately
  reports zero stars and sinks. This is a roster observation, not an
  independently verified full particle-mass census.
- The suggested `pressure_fix=.true.` gate cannot run under the current
  QUMOND composite evolution contract. `patch/lagRamses/poisson_commons.f90`
  explicitly rejects that setting. Do not bypass the guard or infer a
  valid dual-energy solution from the review. Enabling such a method
  would require a separate design and validation of the coupled update.
- The translated-initial-condition test 1767144 was still running at
  the time of this review. Periodic-origin covariance is not established
  until the result has been checked.

The earlier fixed-grid limiter study found 99.86% activation for a
particular ΛCDM test, not for the 256³ QUMOND parent. The present gates
contain no measured 256³ activation rate or entropy budget, so the
reviewer's extrapolation to that parent remains unverified. The existing
positivity check must remain enabled in all continuations.
