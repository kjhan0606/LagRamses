# Baryon-only GR transfers for the QUMOND zoom comparison

Grammar job `1272226` generated the 102,400-sample CAMB table and completed on 7 November 2026 in 27 h 54 min. Comparison job `1272228` finished in 4 s. Both jobs exited with code `0:0`. The original generation and comparison manifests passed on 2 December 2026. The 199 MB transfer table remains under `/gpfs/kjhan/RAR_QUMOND/analysis/q_camb_full_l10_k102400_1272226/`. The original comparison is under `/gpfs/kjhan/RAR_QUMOND/analysis/q_camb_k102400_compare_1272228/`.

## Parent-grid sampling result

The two tables differ in `k_per_logint` (51,200 versus 102,400). They use the same CAMB 1.6.5 accuracy settings, matter inventory (baryons and no CDM), starting redshift 49, and maximum wavenumber. The comparison uses signed linear interpolation in log wavenumber and weights by the number of modes on the periodic `256³` grid in a 25 Mpc/h box. The limits were 1% RMS difference relative to the denser table and 0.1% sign disagreement after excluding reference amplitudes below 1% of the band RMS.

| Wavenumber (h/Mpc) | Density RMS difference | Velocity RMS difference | Density sign disagreement | Velocity sign disagreement |
|---:|---:|---:|---:|---:|
| 4–8 | 0.481% | 0.484% | 0.000% | 0.000% |
| 8–16 | 0.939% | 0.945% | 0.005% | 0.016% |
| 16–32 | 1.903% | 1.914% | 0.332% | 0.341% |
| 32–56 | 3.385% | 3.412% | 0.808% | 0.775% |

Both fields met the limits in each band below 16 h/Mpc and failed them in the last two bands. The denser table serves as the comparison reference. Its convergence, the numerical accuracy of the realized GRAFIC fields and the validity of the GR perturbation prescription under QUMOND remain open. The [original result](summary.json) includes the CAMB settings, mode counts and all bands.

## Implications for Group 434

- The historical gas-only QUMOND level-8/9 diagnostic (`1269585`) used an exploratory region derived from a different z=4 ΛCDM member trace. Its transfer file is byte-identical to the sparse GR table used in the historical uniform pair (`1260246`). The Group 434 ΛCDM zoom (`1594575`) has a separate target trace and reaches level 12. The uniform QUMOND and ΛCDM pair has identical archived level-8 white-noise hashes. For the two zoom directories, the level-8 seed matches and the archived white-noise hashes differ. Their logged domain shifts also differ: `(119, -82, -117)` and `(-50, 119, 10)`, respectively. Establish common base phases by comparing the fields after undoing those translations, and verify fine phases separately when generating a matched pair.
- The 102,400-sample table ends at 118.77 h/Mpc. The comparison checked modes through 55.72 h/Mpc, the level-8 grid corner. For a 25 Mpc/h box, level 12 has an axial Nyquist frequency of 514.72 h/Mpc and a grid corner of 891.52 h/Mpc. These are geometric bounds. A zoom IC prescription must verify how the multilevel generator handles its usable Fourier band and any declared cutoff before using these tables at finer levels.
- A fixed high-resolution region from the Group 434 trace could test QUMOND within that selected initial patch. A comparison of galaxies formed in both models requires tracing each galaxy to its own initial region and checking the achieved resolution. For cosmological QUMOND, the starting density and velocity, background and physical acceleration scale must be specified consistently. The selected baryon-only Λ-like background with GR transfers remains a conditional model.

The [Group 434 initialization result](../lcdm_g434_density_reader_1595548/README.md) supports a short ΛCDM initialization step. The [Astra review](../astra_topjournal_review_20261202/README.md) describes the separate test of rotation-curve features in observed galaxies using prescribed baryon fields. That test can proceed independently of the cosmological transfer prescription.
