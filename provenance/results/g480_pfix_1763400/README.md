# Group 480 pressure correction diagnostic build

The [isolated build](../../tools/g480_pfix_build.sbatch) uses 56bc54a3 with the original [Group 434 source manifest and flags](../g434_birth_1752438/physics_sources.sha256). It checks the compiler version, embedded stellar table, compiled Godunov source path, command, binary markers and shared library resolution. The [diagnostic](../../tools/g480_pfix.inc) is inserted only into the isolated build. The original run and source checkout are unchanged.

When RAR_PRESSURE_RECEIPT=1 the routine reads leaf cells at the end of set_uold. The post-flux array unew already includes gravity and pdV terms. At this point uold has been copied from unew with the pressure replacement applied. The test requires a zero polytropic floor, three spatial dimensions and no extra energy variables. The difference in total energies isolates the signed replacement before gravity synchronization, restriction and cooling. A changed cell means a nonzero stored energy difference. Equal-value replacements are invisible.

Each MPI reduction records coarse index, AMR level, code time, leaf count, changed cells, nonpositive internal energies before and after, nonfinite states, positive and negative energy increments, signed internal energy before and after, and the sum of absolute internal energies before. All energy sums include cell volume and use code units. Repeated visits are updates rather than distinct spatial locations.

This build does not establish replay or physical accuracy. The [reference run](../g480_twelve_1763185/README.md) is the required evolution control.

Grammar 1763400 completed at 0f65475c in three minutes. The [binary hash](binary.sha256) identifies the executable in /gpfs/kjhan/RAR_QUMOND/builds/g480_pfix_1763400. Verify the compact record with `sha256sum -c artifacts.sha256`.
