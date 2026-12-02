# Group 434 ΛCDM level-12 initial fields

Grammar job `1594575` generated the two-fluid MUSIC initial conditions at redshift 49 for the photometrically selected group 434. It ran on `grammar025` on 2 December 2026 and completed in 22 minutes 43 seconds with Slurm state `COMPLETED` and exit code `0:0`. The MUSIC step's maximum resident memory was 48,406,864 KiB. The IC and working files occupy 26,501,272,945 bytes. No RAMSES evolution was run.

The source revision was `81ce1803c7646121952e5ee7e46585a6121ede52`. The original output is `/gpfs/kjhan/RAR_QUMOND/initial_conditions/lcdm_g434_multifluid_l12_1594575`. The effective configuration, input and parent checksums, original artifact manifest, job script, completion marker, and compact audit outputs are archived here. The large initial fields remain in the original output directory.

All 2,196 traced parent cells are covered by the level-8 refinement map. After registering the base-grid shift, the gas-density field has Pearson correlation 0.99982196 with the parent field and an RMS difference of 0.01887 times the parent RMS. The componentwise gas and CDM base-grid velocity correlations exceed 0.99993. These are descriptive field checks; they do not establish evolved-halo particle count, contamination, or force convergence.

## Finest mask within the parent halo trace

We matched the archived trace IDs to the redshift-zero DMO parent snapshot and measured the particle radii from the periodic HOP center. The provisional parent $R_{200c}$ is 115.25 kpc. We applied the MUSIC shift to the inferred initial cell of each ID and counted marked cells in each corresponding $16^3$ block of `level_012/ic_refmap`. The GRAFIC header fixes the finest mesh spacing and origin and gives an inferred CDM particle mass of 24,891 solar masses. [Trace definition and parent snapshot](../lcdm_photometric_zoom_1578501/README.md) · [Coverage script](audit_trace_coverage.py) · [Counts and input hashes](trace_coverage.json)

| Radius in the parent snapshot | Parent cells | Partially marked parent cells | Marked level-12 cells / total in trace | Marked volume | Marked volume with one parent-cell buffer |
| --- | ---: | ---: | ---: | ---: | ---: |
| $R_{200c}$ | 1,336 | 2 | 5,471,440 / 5,472,256 | 99.9851% | 98.3052% |
| $2R_{200c}$ | 1,907 | 5 | 7,808,248 / 7,811,072 | 99.9638% | 98.0623% |
| $3R_{200c}$ | 2,196 | 12 | 8,983,880 / 8,994,816 | 99.8784% | 96.6433% |

Every traced parent cell has some finest coverage. The two partly covered cells in the $R_{200c}$ trace contain 3,824 and 3,552 marked level-12 cells out of 4,096 each. Their associated parent particles have final radii of 0.807 and 0.523 $R_{200c}$. The buffer includes every parent cell touching a traced cell at a face, edge or corner, with periodic wrapping. Each ratio is an initial volume fraction for particles selected at redshift zero.

The count of 5.47 million marked cells supports the previously estimated particle budget if the descendants of the traced volumes stay in the halo. The density initialization expanded the AMR hierarchy beyond the geometric mask. A saved state is still needed to measure how particles of each mass occupy the mesh. The evolved zoom must count the finest CDM particles and measure the low-resolution mass fraction in the new halo's $R_{200c}$. If the extent of the finest region needs increasing, the MUSIC ellipsoid can be specified using vertices of the traced cells. The current point file uses cell centers, and the ellipsoid plugin expands the finest region by one finest-cell width. The general padding parameter sets coarser-level envelopes. Coverage should be checked on the new mask before using a larger region. [AMR spatial check](../lcdm_g434_density_reader_1595548/README.md)

## Hydro readiness is not established

The geometry audit reports one level-11 raw-array cell with gas density contrast `delta_b <= -1` (minimum −1.10175) and 88 at level 12 (minimum −1.39942). The generation marker covers only the listed generation and audit steps. A separate lagRamses run subsequently measured the density correction on the actual AMR hierarchy and completed one main step. See the [initialization test](../lcdm_g434_density_reader_1595548/README.md) for those results and the limits on using this realization in a full hydro calculation.

The parent-normalized transfer functions also differ from an independently recomputed CAMB reference in the high-k base-grid bands by approximately 1.9% in density power and 3.3% in velocity power. This follows from the chosen parent normalization and growth conventions; it is a separate modeling uncertainty. [Reference calculation](../lcdm_base_camb_spectra_1578580/README.md)
