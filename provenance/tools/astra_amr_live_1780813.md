# A forced flux across one MPI boundary in the ΛCDM zoom

Grammar build 1780682 (73b8d594) compiled an isolated copy of the hydro
update. The solver step 1780700.0 (runner fb89d234) completed in 8 min
15 s with no dumps or backups. All eight single-thread MPI ranks ran on
one node. L8–L14 took one common step of 0.003956210437667806 in code
units. L15 was empty. The input deck came from the matched ΛCDM run
1776256. The production source was unchanged.

One subface received a deliberately diffusive local Lax–Friedrichs flux.
The fine cell on rank 1 at L14 (8064, 8114, 8192) and the coarse cell
on rank 2 at L13 (4031, 4057, 4096) shared this flux. Relative to the
original face flux the density increments changed by +7.74083504e−7
and −9.67604381e−8 respectively. The coarse cell has eight times the
volume. The comparison uses the two fluxes recorded in this step.

The audit reconstructed both updates across all 18 components and
distinguished each from the update with the original flux. The recorded
sender ghost contribution matched the reconstructed sum. After reverse
exchange the largest absolute discrepancies were 5.00e−16 on the fine
cell and 3.05e−16 on the coarse cell. After the first gravity half kick
both discrepancies were at most 1.28e−21. Across all leaves the volume
integral of the transport increment before gravity work gave residuals
of −5.57e−21 in mass, at most 1.10e−25 in each momentum component and
2.22e−29 in gas energy. The largest absolute residual divided by the sum
of absolute pre- and post-transport content for its field was 1.65e−19.
After synchronization and before cooling the minima were 0.08001588
in density, 1.32458393e−13 in thermal energy density and zero in
passive densities.

No limiter activated naturally among 1,039,680 coarse–fine subfaces
and 149,262,651 same-level faces. This positive control verifies one
modified flux path. It leaves natural limiter activation, asynchronous
subcycling, inter-node exchange, evolving refinement, QUMOND and
scientific accuracy untested. The transport residual excludes gravity
and cooling and cannot establish cosmological energy conservation.

## Preserved records

Batch 1780700 failed after the successful solver step because Intel
wrapped list-directed records. Recovery job 1780765 matched the
output policy text file in its dump check. Job 1780786 read a rounded
Fortran HUGE value as infinity on empty partitions. Audit 1780813
(28c117a3) passed on the preserved records. Only the six zero-leaf
minimum records from rank 6 at L8 and L9, with the exact three sentinel
strings, receive special handling. All populated records must be finite.
The verifier is specific to this layout. No solver rerun was required.

- Effective inputs and rank records are in
  `/gpfs/kjhan/RAR_QUMOND/runs/astra_amr_live_run_1780700/`.
- The independent report and hash manifest are in
  `/gpfs/kjhan/RAR_QUMOND/analysis/astra_amr_live_audit_1780813/`.
  Check them there with `sha256sum --strict -c artifacts.sha256`.
    37641bdeef7be3e91043a535eab1bc021aa1253ca23f5f80b243681deccf2fc8  /gpfs/kjhan/RAR_QUMOND/analysis/astra_amr_live_audit_1780813/audit.json
    7b052b7f99dc097fc7275a133694740eba2a093852803753b33f78cd5c4fb5dd  /gpfs/kjhan/RAR_QUMOND/analysis/astra_amr_live_audit_1780813/artifacts.sha256
