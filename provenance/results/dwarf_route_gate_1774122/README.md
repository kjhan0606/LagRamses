# Restoring the dwarf parent on 24 ranks

Grammar 1774122 completed the step from checkpoint 3 on 24 ranks in
8 min 1 s. The input came from the 32-rank run 1756863. Build 1774119
applied the Hilbert extent correction and the isolated DMO HDF5 particle
routing patch. Before tree initialization it called the existing binary
restart redistribution routine. The [independent inventory](../dwarf_route_audit_1774138)
verified kinetic energy, mass, count and the sum of IDs at that stage.

| Main step 1375 | Original | [Before routing](../dwarf_restart_gate_1773888) | After routing |
|---|---:|---:|---:|
| Level 10 grids | 17471328 | 17390082 | 17471328 |
| Level 11 grids | 8001167 | 7581279 | 8001167 |
| Potential energy | −0.00368 | −0.00343 | −0.00368 |
| Kinetic energy | 0.00261 | 0.00247 | 0.00261 |
| Reported mass error | 0 | 0 | 0 |
| Scale factor at fine step 2712 | 0.5419 | 0.5419 | 0.5419 |

The printed energy values passed the unchanged 1% comparison. The
reported agreement covers one coarse interval at log precision. It
does not establish particle-by-particle equivalence, late-time convergence
or validity of this patch for gas, stellar or sink restarts.

The restart test used /gpfs/kjhan/RAR_QUMOND/runs/dwarf_route_gate_1774122/effective.nml
and wrote no new snapshot. The continuation submitted at 0a04ffba is
1774170. It will check /gpfs/kjhan/RAR_QUMOND/runs/dwarf_z0_resume_1774170/effective.nml
against this test with nstepmax=10000 and aout=1.0. It schedules one final
output plus at most one USR1 checkpoint, 25.9–35 GB each. The submission
check found 169 TiB available. Successful completion and a validated
redshift-zero file are prerequisites for 1774171 (catalogue), 1774172
(tracing), 1774173 (overlap), 1774174 (pair check), 1774175 (regions)
and 1774176 (apertures).
