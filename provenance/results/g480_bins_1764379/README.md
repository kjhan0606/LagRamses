# Group 480 temperature distribution build

Grammar 1764379 completed the isolated CPU build at a1fa38cb using solver 56bc54a3. The previous pressure receipt and total region moments remain active. At the synchronized after-cooling call the [diagnostic](../../tools/g480_bins.inc) also accumulates count, mass, internal energy, mass-weighted squared specific internal energy and kinetic energy by refinement level, tracer region and quarter octave in specific thermal energy. Extreme bins include the tails. The update does not write the hydrodynamic state. All ranks reduce the same fixed-size table.

The [build](job.sbatch) compares compiler commands and original physics inputs with the reference. This receipt identifies the binary without storing it. It does not establish that temperature distributions have converged. Verify retained records with `sha256sum -c artifacts.sha256`.
