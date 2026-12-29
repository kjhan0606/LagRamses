# Which wavelengths set the gas density in the G451 zoom at redshift 99?

The original white noise and the baryon-only transfer function predict
the smooth density field in G451 before any nonlinear evolution.
A reconstruction from wavelengths of at least 3.125 comoving Mpc/h
leaves a relative rms difference of 0.0303 per cent in the QUMOND
initial conditions and 98.9 per cent in ΛCDM. The same cutoff omits
much of the ΛCDM signal. The percentages measure the error of a
deliberately truncated reconstruction.

## Prediction for the actual phases

Grammar job 1890674 used the G451 realisation in the periodic box
of comoving side $L=25\,h^{-1}{\rm Mpc}$. Write $k_f=2\pi/L$ and
$k=k_f|\mathbf j|$. We took a unitary Fourier transform of the same
$256^3$ array of white noise for each calculation. For each nonzero
mode we multiplied the complex coefficient by

$$
\sqrt{A k_f^3 k^{n_s}}\,T_b(k).
$$

We used the recorded MUSIC normalization $A=3.02318319258\times10^{-11}$,
$n_s=0.965$ and the CAMB baryon density column including the division
by the squared comoving wavenumber in inverse Mpc in the CAMB convention. We
interpolated the positive ΛCDM transfer logarithmically and the signed
baryon-only transfer directly, both with natural cubic splines in log k.
We fitted no amplitude or phase. At $0<|\mathbf j|\le8$ the predicted
coefficients differ from the saved base grid by 0.0129 per cent in
ΛCDM and 0.000154 per cent in QUMOND, relative to the measured norms.

We evaluated the Fourier sum at the centres of the level 12 cells
in each of the [2,014 common parents](../g451_matched_density_1890450/).
For each field we subtracted the regional mean. The relative distance
is the rms of the difference divided by the rms of the measured field.
The inner product is normalized by the product of both norms.

| Model | Maximum mode radius | Predicted rms | Measured rms | Inner product | Relative distance |
| --- | ---: | ---: | ---: | ---: | ---: |
| QUMOND | 1 | 1.7464e-5 | 1.7676e-5 | 0.999626 | 0.02972 |
| QUMOND | 4 | 1.7674e-5 | 1.7676e-5 | 0.99999984 | 0.0005831 |
| QUMOND | 8 | 1.7675e-5 | 1.7676e-5 | 0.99999996 | 0.0003025 |
| ΛCDM | 8 | 0.009525 | 0.092982 | 0.1572 | 0.9891 |

After removing a separate mean and linear gradient in each parent,
the relative distance for QUMOND rises to 11.5 per cent at the same
cutoff. The [measured rms](../g451_matched_density_1890562/) of
the residual is only $3.157\times10^{-9}$.

## Power expected before generating a zoom

We also summed the variance over the full periodic $4096^3$ Fourier
lattice at the finest spacing. The largest wavenumber is
$891.52\,h\,{\rm Mpc}^{-1}$. Both input tables cover the whole lattice.
This calculation averages over Gaussian phases without selecting a halo.
It does not include the window of the G451 region or the nested grid
interpolation. The regional rms above and the ensemble rms below
therefore have different definitions.

For each Fourier wave the constant projection on a cube of $16^3$
cells has power $C_x C_y C_z$, where $C_i$ is the squared modulus
of the one-dimensional mean of the wave. If $S_i$ is the power in
the centred linear coordinate along axis $i$, subtracting a plane
also removes $S_x C_y C_z$ and both cyclic permutations. The code
sums the weights by squared integer radius using discrete convolutions.
Direct sums check a smaller cube and replace the lowest shells to
avoid numerical cancellation. The sums over all modes recover the
numbers of independent components removed by both fits.

| Density field | Full rms | rms after subtracting a parent mean | rms after subtracting a parent mean and gradient |
| --- | ---: | ---: | ---: |
| ΛCDM | 0.093942 | 0.075812 | 0.069322 |
| QUMOND | 1.46012e-4 | 1.03375e-6 | 3.29790e-9 |
| QUMOND with extended table | 1.46011e-4 | 1.03374e-6 | 3.29783e-9 |
| Difference between the two QUMOND fields at fixed phases | 3.06495e-9 | 9.19197e-10 | 5.35166e-10 |

Modes with $|\mathbf j|\ge128$ carry 62.34 per cent of the expected
density variance in ΛCDM and a fraction of $1.249\times10^{-11}$
in QUMOND. The radial boundary equals the axial Nyquist frequency of
the base mesh. Some diagonal modes above the boundary still fit on
the base mesh.

The [extended table](../qumond_z99_l13_transfer_1767533/) changes the
full QUMOND field by only $2.10\times10^{-5}$ of the original rms.
After subtracting local means and gradients the relative difference
reaches 16.2 per cent. We squared the difference between signed
transfers before summing over modes. Comparing the two rms amplitudes
alone would miss the discrepancy. The result limits interpretation of
the smallest residuals. It neither establishes numerical convergence
nor identifies a force-law effect.

The [predictions](predictions.json) include all cutoffs, the weighted
variance per band and the comparison against the saved zoom. The
[script](../../tools/g451_transfer.py) ran at the [recorded revision](revision.txt)
for 17 seconds on one Grammar CPU. No gas was evolved and no snapshots
were written. Use `sha256sum -c artifacts.sha256` to verify the compact
archive. The input manifests refer to the original files on Grammar.
