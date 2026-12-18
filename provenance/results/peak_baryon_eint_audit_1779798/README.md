# Negative internal-energy alerts in the gas-only parent runs

Grammar job 1779798 checked the archived rank logs and their recorded
checksums for the QUMOND and Newtonian baryon-only 256³ parent runs. It
checked 16 rank logs per run, the full sequence of coarse-step markers,
and both cooling inventory records per step on rank 0. The executed
source revision is `5af01522`. All three runs reached the same saved
epoch near z = 49.

| Model | Source job | Steps | `godunov+sync` negative-energy alerts |
|---|---:|---:|---:|
| QUMOND | 1774530 | 621 | 0 |
| QUMOND, smaller time step | 1776009 | 1242 | 0 |
| Newtonian baryons | 1774584 | 621 | 0 |

In the archived source at `e8e7d95`, the per-level diagnostic scans leaf
cells and prints only when internal energy is negative. The absence of
alerts applies only to that diagnostic call. It does not establish
positivity at every substep, after every operation, or at any later epoch.
The published composite-force path and initial conditions differ from the
LCDM runs, so this comparison does not isolate a cause of their failures.
See [the LCDM count](../peak_eint_counts_1779743/) for the independent
finding of negative internal energies in both LCDM time samplings.

This is a log audit, not a new simulation. The completion marker means
that the audit ran; it does not certify the physical correctness of any
of the parent runs.
