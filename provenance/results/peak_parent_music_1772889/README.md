# Paired seed-zero MUSIC initial conditions at z = 99

Grammar 1772889 used the seed-zero white noise from the non-repeating
[100 Mpc/h experiment](../peak_random_parent_1772856/README.md). MUSIC
read the same cache in both branches. Both 256³ unigrid runs used the full
sampled spectrum. The force diagnostic used a spherical cutoff at Fourier
radius 112. Sharing noise does not imply identical high-frequency support.

The independent replay verified the extended GRAFIC headers, positive gas
density, signed gas density and all three peculiar velocity components in
each branch. In ΛCDM it also checked the three CDM displacement and three
CDM velocity components. On all nonzero modes excluding Nyquist planes,
the largest relative rms difference was 1.35e-7 for the Q gas contrast.
The Q input uses a GR baryon-only transfer and a Λ-like background.

An earlier attempt (1772886) looked for a transfer coverage message in
standard output. The successful runner checked the MUSIC configuration
log instead, and verified all fourteen fields after generation. The two
complete manifests were checked on Grammar. The raw fields and caches
remain in /gpfs/kjhan/RAR_QUMOND/initial_conditions/peak_parent_music_1772889.
The compact files here document inputs and residuals. The initial
conditions alone do not test the hydrodynamics or either gravity solver.
