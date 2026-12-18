# Initial velocity control on the calibrated baryonic hierarchy

Grammar 1782422 prepared 21 corrected float32 velocity files, reusing the
raw 1782392 transfer and rechecking against the calibrated MUSIC fields in
1781057. The other 49 fields link to the original calibrated gas input.
The initial 1782399 attempt failed its mass check by 2.43e-8. The corrected
conversion uses the double namelist baryon density and the float32 header
matter density, as the actual reader does. The tolerance stayed unchanged.

MUSIC already incorporated each transfer's velocity normalization.
All seven GRAFIC levels share astart, H0, geometry and baryon density.
At that common epoch the lagRamses init_time.kjhan.f90 and
init_flow_fine.f90 factors reduce to dfact=1, vfact(1)/vfact(level)=a/H0
and dx_loc/dxini=1/L_Mpc. Peculiar km/s therefore convert to code
velocity with a/(100 L_Mpc_over_h), where L_Mpc_over_h is the numerical
side length in Mpc/h. Applying another aH/h or growth correction would
change the donor peculiar field. The live reader measured
1,000,000.015787781 km/s per code velocity unit.

The same bulk offset in km/s was added at every level to match the
original density-weighted baryon momentum. The vector was
(-3.1847775e-5, 4.2520954e-5, 3.5402210e-6). Initial estimates used
the step-8 pilot 1776625 geometry. Grammar 1782424 then ran the actual
calibrated initializations with each velocity choice on 16 ranks across
grammar001, grammar059 and grammar060. This isolated build relinked the
1776581 objects with an instrumented copy of qumond_composite_runtime,
stopping before the very first force publication. It wrote signed
owner cell keys for every active cell, positive for leaves. No simulation
snapshots or backups were written.

Both owner lists agreed, including all refined parents. Each key was unique,
the root was complete and every refined parent had its eight children.
All seven actual leaf hashes matched the provisional masks. The 47,607,589
leaves covered volume one. Each initialization had gas mass
1.0000000242624536 and mask mass 6.852131458597354e-6. Integrated thermal
energies were 1.661468390781762e-12 and 1.6614683907817634e-12 in code
units. Float32 re-encoding left at most 3.40e-7 km/s in the measured bulk
difference, or 3.40e-13 code momentum per component. The global bound on
the added velocity jump was 7.09e-6 km/s. The independent 1782423 test
also sampled the coarse-fine interfaces on the verified topology.

The live inputs and keys remain in /gpfs/kjhan/RAR_QUMOND/analysis under
astra_velocity_prepare_1782422 and astra_velocity_reader_1782424.
The reader proves initial registration. It never solved the force or took
a hydrodynamic step.

## Conditional evolution

Revision e0a8c669 submitted two missing baryon-only calculations.

| Gravity | Original velocity | Exchanged velocity | Required successful jobs |
|---|---:|---:|---|
| QUMOND | 1782177 | 1782431 | 1782177, 1782426 |
| Newtonian | 1782256 | 1782432 | 1782256, 1782426 |

Each run keeps the original 1776581 binary, FRW cooling clock, varmax=4,
19 fields, composite L14 birth gate and source physics. It uses 16 MPI
ranks, one thread per rank, 20 GiB per CPU and shared placement. Nine
steps of 0.0425 produce one HDF5 checkpoint at step 8, expected
a=0.01007596192292711. The pair has a 64 GiB budget with 128 GiB
available required at launch. Reuse depends on completion, clock,
checksum, topology, initial force and thermodynamic checks.

This deliberately breaks the transfer relation between density and velocity.
It tests how the early gravity response depends on seed velocity. Both
gravity branches use a baryonic background without live CDM. No galaxy
formation or observational RAR inference follows from this control.
