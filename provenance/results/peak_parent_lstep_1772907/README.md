# Native ΛCDM startup on the 100 Mpc/h parent

Grammar 1772907 read the [paired seed](../peak_parent_music_1772889/README.md)
on eight ranks. It completed two steps in 63 s. The fixed 256³ mesh has
16,777,216 gas cells and 16,777,216 CDM particles. Each rank read
2,097,152 particles. The FFT solve completed. The source inventories
preserved both counts and gave gas and CDM mass fractions of 0.1565133345
and 0.8434866655 at a = 0.0122774244. The log records a final mcons of
−1.06e-15 and econs of 1.67e-3. The latter is not evidence of converged
energy evolution.

The parent includes cooling, heating and stellar channels. Neither stars
nor sinks formed. The accretion aperture is unresolved, so sinks and AGN
are disabled. Dust and radiation transport are off. No snapshot or backup
was written. This early check cannot establish evolved zoom resolution,
or a matched galaxy. The subsequent comparison uses the QUMOND snapshot
epoch. Run sha256sum -c artifacts.sha256 for the compact validation.
