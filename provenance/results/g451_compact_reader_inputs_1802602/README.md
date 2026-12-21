# Paired G451 reader inputs with a compact refinement mask

Grammar job 1802602 wrote and re-read the GRAFIC masks for ΛCDM and baryon-only QUMOND on levels 8 through 12. The selection includes all 2,015 traced parent cells and all 8,253,440 finest cells within them. Each traced parent has a buffer of four fine cells on every face. The entire buffer lies inside the original MUSIC mask. The new mask selects 10,128,384 finest cells including the buffer. Both gravity models use the same flags. Each file carries its own cosmological header.

The density, velocity, and CDM displacement fields point to the original files. The field manifests confirm matching chemistry, and the two effective model namelists agree byte for byte with their respective original decks. The refinement mask and its passive tracer are the only field entries whose digests changed. The estimated ΛCDM hierarchy contains 4,154,295 octs and 29,080,066 particles. The original ellipsoidal mask had [51,043,042 particles](../zoom_first_mass_1801836/). Both counts refer to the whole initial domain.

The two lagRamses reader and first-step jobs are 1802604 (QUMOND) and 1802605 (ΛCDM). Both suppress snapshots and backups. These inputs are a separate G451 control for the planned G487 and G503 masks. The original G451 time evolution still uses its ellipsoidal mask.
