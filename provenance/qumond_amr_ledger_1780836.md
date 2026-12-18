# Synchronized QUMOND AMR flux check

Grammar 1780836 used revision `2db8927be50ed7db041fa2c5276c134cc3aaf98c`
and completed one synchronized step of the L8–L14, baryon-only pilot.
The job used 16 MPI ranks on one node, started at a=0.01, and ended at
0.01000222816632185. The leaf count remained 47,607,589. The code used
cooling and stellar source channels, but formed no stars or sinks.
No new snapshots or backups were written. The initial conditions use
the earlier pilot normalization, not the subsequent reference-As fields.

The receiver audit examined 973,320 coarse–fine subfaces, including
2,136 between MPI ranks. It checked all 18 stored components against
received updates. The largest scaled error was 1.221e-15. Every checked
internal-energy stage was positive, and no flux limiter activated
naturally. The two field-solver relative residuals were at most
9.964e-10. The exact metrics and definitions are in `ledger.json` and
`summary.json` under `/gpfs/kjhan/RAR_QUMOND/runs/peak_ledger_qrun_1780836`.
The job finished with `Q_LEDGER_VERIFIED`.

This result tests a single early synchronized step, not the evolution
of a galaxy or a physical RAR. Inter-node AMR communication, natural
limiter activation, asynchronous subcycling, later star and sink
feedback, and force convergence at observed galactic radii remain
unverified by this job. Remote counts refer to MPI ranks on the same
node. The earlier forced-face LCDM test is a different positive control.

SHA-256 values for the original receipt are

- `artifacts.sha256`: `7a8e6df535bc0d521a4ee0c9eecc42561585774706dd6741d13ea48971ee35c1`
- `ledger.json`: `e0f179032aafa234b24894380dcf95e51008a14acf03fd7c57f418d2661466c8`
- `summary.json`: `b7803e814fbc14712fcdb54f060ccf9c99028a728c92cef29ba261b6d368d83b`
