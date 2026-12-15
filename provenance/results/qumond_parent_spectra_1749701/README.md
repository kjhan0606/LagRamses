# Baryon spectra at redshift 49

Grammar 1749701 completed in 13 seconds at revision 77ed0ee. The [runner](../../tools/qumond_parent_spectra.sbatch) verified the 12 archive files before and after analysis and matched both white-noise files byte for byte. The full manifest includes the job script and two Python sources available from the pinned revision. No new initial conditions or snapshots were written.

The [estimator and conventions](../qumond_gr_transfer_sampling_1272228/README.md) use a 25 Mpc/h box and a 256³ mesh. Q denotes the baryon-only GR seed intended for QUMOND and L the LCDM GR seed. Both use a common primordial normalization in memory. Ratios are Q/L RMS amplitudes for density contrast and dimensionless convergence, followed by signed density correlation. The final two columns give relative RMS differences after multiplying each field by the opposite branch's signed transfer. See [all powers and within-branch checks](spectra.json).

| k (h/Mpc) | modes | density RMS ratio | convergence RMS ratio | density r | density residual | convergence residual |
|---|---:|---:|---:|---:|---:|---:|
| 0 to 0.5 | 26 | 0.012933 | 0.010773 | 0.73074 | 1.511e-10 | 1.6536e-11 |
| 0.5 to 1 | 224 | 0.00032337 | 0.00027012 | 0.53942 | 1.7225e-09 | 3.1918e-09 |
| 1 to 2 | 1852 | 1.6639e-05 | 1.3903e-05 | -0.30749 | 7.8085e-08 | 2.6067e-07 |
| 2 to 4 | 14776 | 1.2616e-06 | 1.0611e-06 | -0.23737 | 2.934e-06 | 1.9021e-05 |
| 4 to 8 | 118164 | 6.9292e-07 | 5.8001e-07 | -0.88051 | 1.366e-05 | 0.00017432 |
| 8 to 16 | 945708 | 3.3939e-07 | 2.8298e-07 | -0.90988 | 6.196e-05 | 0.001604 |
| 16 to 32 | 7566332 | 1.5331e-07 | 1.2798e-07 | -0.94022 | 0.00035635 | 0.018367 |
| 32 to 56 | 7934292 | 4.0378e-08 | 3.4423e-08 | 0.5747 | 0.0032244 | 0.27283 |

Density correlations change sign despite identical input noise. The signed transfers account for the contrast closely at low k. Treat both bands starting at 16 h/Mpc or above as sampling diagnostics. In the last band the convergence residual reaches 27% and the internal Q density versus convergence product residual reaches 21%. Common filtering errors can cancel even in bands with small residuals.

The archived mixed GR gauges and different background expansion histories limit interpretation. No relativistic MOND growth or nonlinear evolution enters the measurement. A comparison of evolved galaxies from these two seeds alone would confound the force law with initial suppression. A separate control must hold the gas fields and background fixed while changing gravity.

## Follow-up test of the final velocity rounding

The updated noise replay adds directional_rounding to the paired
convergence report over all retained modes and separately in the
two bands above 16 h/Mpc. Job 1749701 predates the test.

Let R be the signed difference of transfer-weighted convergences
in one band. Set U = R / rms(R), with real FFT multiplicities.
For each velocity component the map from normalized Fourier
velocity to R multiplies by -i k_j G. The real gain G is the
opposite transfer divided by the branch amplitude and velocity
normalization, with a minus sign for LCDM. Transform i k_j G U
back to real space with an unnormalized inverse FFT to obtain H.
Set excluded modes to zero. Parseval gives

    rms(R) = sum_{branch,j} mean(H_j e_j)
           <= sum_{branch,j} mean(abs(H_j) b_j)

if the entire residual comes from velocity rounding errors e_j
bounded cell by cell by b_j. Use half the larger adjacent binary32
spacing as b_j. Allow arbitrary correlations between components and
between the two initial conditions. Each term on the right is an
axis_bound. Their sum is the projected_bound in the residual units.
The right side is attained along U by choosing e_j = sign(H_j) b_j
in the relaxed symmetric error box. The resulting field need not
reproduce the full vector R. A ratio above unity beyond numerical
uncertainty excludes final rounding alone under the assumed transfer
conventions. A smaller ratio leaves the cause open. The script keeps
the six exponent grids in memory and writes no additional fields.
