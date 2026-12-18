# Native QUMOND startup on the 100 Mpc/h parent

Grammar 1772901 completed two gas steps in 57 s on 16 ranks. It used
the [paired seed](../peak_parent_music_1772889/README.md) and the same
composite FFT binary as 1766826. The mesh was fixed at 256³. Level 9
was reserved for the composite solver history. No zoom refinement took
place. Cooling, heating and stellar channels were active. No star formed.
Sink formation and AGN feedback were off because the parent does not
resolve the accretion region. Dust and radiation transport were off.

The maximum relative field residual was 6.314e-13. At a = 0.0100378824
the code reported a gas mass of 1.00000002426079. Neither snapshots nor
backups were written. The two-step ΛCDM test ended at a different epoch.
The first QUMOND crossing of a = 0.020 defines the epoch for comparison.
The input uses a phenomenological baryon-only GR transfer.

Run sha256sum -c artifacts.sha256 for the compact validation. The full
input manifest references files on Grammar.
