# Native L12 initialization for the G451 resolution control

The lagRamses reader loaded the L8–L12 part of the archived ΛCDM and
QUMOND zoom inputs at redshift 99. The [input check](../g451_grafic_cutoff_1911436/)
had established which fields were shared with the L13 archive. This test
checked the mesh that each executable actually built. We set the L12
refinement map to zero and kept the original zoom tracer in its separate
hydro slot. The ceiling for adaptive refinement was L20.

| Model | Grammar job | Initial maximum level | Initial leaf cells | CDM particles |
| --- | ---: | ---: | ---: | ---: |
| ΛCDM | 1911553 | 12 | 21,448,855 | 21,448,855 |
| QUMOND | 1911504 | 12 | 20,815,250 | 0 |

Both solvers took one hydro step and produced zero snapshots and backups.
The inventory gives hydrogen and helium fractions of 0.76 and 0.24 in
each model. The ΛCDM box mass fractions are 0.15651333 in gas and
0.84348667 in CDM. The QUMOND gas mass is 1.00000002 in units of its
baryon-only box mass. Its largest relative solver residual was
9.91 × 10⁻¹⁰ across the published QUMOND fields.

The ΛCDM executable uses the G451 production object set from Grammar
1791971. [Build 1911552](lcdm_relink/) replaced the initialization object with the
previously tested option that reads the per-level refinement maps and then
restores the stellar-birth selector. The runtime logs show every
restoration from L9 through L12. The QUMOND executable used its native
map-based reader. The QUMOND MPI step exited successfully. Its Slurm
wrapper reported a failed assertion because it treated the first
post-update inventory as a measurement at the starting scale factor.
Replaying the corrected audit on the original files found a starting
scale factor of 0.01 and an inventory scale factor of 0.0100094704.
The [Slurm record](slurm.psv) preserves both exit statuses.

The actual G451 L12 readers are queued as Grammar jobs 1911590 and
1911591. They depend on the L12 cutoff view (1911440) and the paired
hydro fields (1911449), both derived from the same L13 initial-condition
job (1911419). The archived reader results establish that the L12 cutoff
is usable for a one-step control. Checking resolution dependence and
measuring rotation curves require the corresponding evolved G451 outputs.

The L13 first-step jobs are 1911644 (ΛCDM) and 1911526 (QUMOND).
Job 1911644 replaced the pending ΛCDM job 1911525 to use build 1911552,
the same executable used for the L12 ΛCDM check. It requires a native
record of the initial refinement map and stellar-birth selector at every
level from L9 through L13. Both L13 jobs depend on the same hydro input
job (1911449). The QUMOND jobs use the native map-based initialization
at both resolutions.

The [validated threaded L13 generation](../g451_l13_parallel_1912083/)
later replaced the pending graph. The L12 reader jobs are now 1912086
and 1912087, and the L13 reader jobs are 1912088 and 1912089. The
reader and initial-refinement settings follow the original plan above.
