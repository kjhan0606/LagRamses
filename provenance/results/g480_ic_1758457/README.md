# Group 480 one-fluid L11 reference at z = 49

Grammar 1758457 completed in 14 min 05 s using revision 48276dac. The [configuration](work/music.conf) uses 1LPT, total matter and the mass-weighted velocity transfer. The coordinates refer to the 25 h⁻¹ Mpc periodic parent. The [denser CAMB table](../lcdm_photometric_l12_inputs_1578517/200/transfer_z49.dat) extends to 1,525 h Mpc⁻¹. Over 1,101 comparison points through the periodic 512³ Nyquist corner the maximum fractional transfer discrepancies were 0.00011902 for density and 0.00011912 for velocity. The [comparison report](comparison/inputs.json) describes the uniform reference. Use [forecast.json](forecast.json) for the zoom dimensions and size.

The L11 rectangle measured 324 × 492 × 218. Of the 11,883,392 marked sites, the [five-radius trace](../ngc1744_regions_1758353/README.md) covers 1,500,160 before displacement. All 2,930 initial parent cells have at least four complete layers at L11. This count spans the buffered region and does not measure membership of the final halo. The displacement in the full high-resolution volume reaches about 14 cell widths along one axis. Check the displaced stencil separately.

All 16,777,216 L8 noise values reproduce the periodic parent to roundoff after registration. The L9 correlation with the periodic parent is 0.999474 and the fractional RMS discrepancy is 0.032425. The [separate noise test](../g480_phase_1758481/README.md) moves the zoom sample in the control, whereas the IC audit moves the periodic reference. Their offset correlations are 0.00534 and 0.00556, respectively.

The full inputs and artifacts are retained under `/gpfs/kjhan/RAR_QUMOND/initial_conditions/dmo_g480_l11_1758457`. The hashes cover the large data files excluded from this archive. Jobs 1758425 and 1758429 stopped during runtime setup. The completed job loads the Intel prerequisites explicitly.

[Audit](audit.json) · [Input hashes](inputs.sha256) · [Output hashes](artifacts.sha256)
