# Group 434 ΛCDM level-12 initial fields

Grammar job `1594575` generated the two-fluid MUSIC initial conditions at redshift 49 for the photometrically selected group 434. It ran on `grammar025` on 2 December 2026 and completed in 22 minutes 43 seconds with Slurm state `COMPLETED` and exit code `0:0`. The MUSIC step's maximum resident memory was 48,406,864 KiB. The IC and working files occupy 26,501,272,945 bytes. No RAMSES evolution was run.

The source revision was `81ce1803c7646121952e5ee7e46585a6121ede52`. The original output is `/gpfs/kjhan/RAR_QUMOND/initial_conditions/lcdm_g434_multifluid_l12_1594575`. The effective configuration, input and parent checksums, original artifact manifest, job script, completion marker, and compact audit outputs are archived here. The large initial fields remain in the original output directory.

All 2,196 traced parent cells are covered by the level-8 refinement map. After registering the base-grid shift, the gas-density field has Pearson correlation 0.99982196 with the parent field and an RMS difference of 0.01887 times the parent RMS. The componentwise gas and CDM base-grid velocity correlations exceed 0.99993. These are descriptive field checks; they do not establish evolved-halo particle count, contamination, or force convergence.

## Hydro readiness is not established

The geometry audit reports one level-11 raw-array cell with gas density contrast `delta_b <= -1` (minimum −1.10175) and 88 at level 12 (minimum −1.39942). The generation marker covers only the listed generation and audit steps. A separate lagRamses run subsequently measured the density correction on the actual AMR hierarchy and completed one main step. See the [initialization test](../lcdm_g434_density_reader_1595548/README.md) for those results and the limits on using this realization in a full hydro calculation.

The parent-normalized transfer functions also differ from an independently recomputed CAMB reference in the high-k base-grid bands by approximately 1.9% in density power and 3.3% in velocity power. This follows from the chosen parent normalization and growth conventions; it is a separate modeling uncertainty. [Reference calculation](../lcdm_base_camb_spectra_1578580/README.md)
